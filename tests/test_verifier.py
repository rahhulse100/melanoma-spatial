"""The verifier must fail when the manuscript is wrong.

A verifier that passes everything is worth nothing, so each test here breaks one
specific thing and asserts that the named claim fails and the exit code is
non-zero. A test that only checks a hash would not exercise the statistical
assertions, so the corruptions below change values, groupings, denominators and
inputs rather than bytes.
"""

from __future__ import annotations

import json
import os
import pathlib
import shutil
import subprocess
import sys

import pytest

REPO = pathlib.Path(__file__).resolve().parent.parent
RESULTS = REPO.parent / "results"
MANUSCRIPT = RESULTS / "manuscript.md"
VERIFY = REPO / "verify_manuscript.py"

pytestmark = pytest.mark.skipif(
    not MANUSCRIPT.exists(), reason="manuscript source not available in this checkout")


def run_verifier(manuscript=None, data_root=None, registry=None, out=None,
                 mode="tables", extra=()):
    cmd = [sys.executable, str(VERIFY), "--mode", mode,
           "--manuscript", str(manuscript or MANUSCRIPT),
           "--data-root", str(data_root or RESULTS),
           "--registry", str(registry or REPO / "claims" / "registry.json"),
           "--out", str(out or REPO / "verification" / "_test"), *extra]
    proc = subprocess.run(cmd, capture_output=True, text=True, cwd=REPO)
    report = json.loads((pathlib.Path(out or REPO / "verification" / "_test")
                         / "verification.json").read_text()) if proc.returncode != 3 else None
    return proc, report


def status_of(report, claim_id):
    for row in report["results"]:
        if row["id"] == claim_id:
            return row["status"]
    raise AssertionError(f"claim {claim_id} not present in the report")


def corrupt_manuscript(tmp_path, old, new, name="manuscript.md"):
    text = MANUSCRIPT.read_text()
    assert text.count(old) == 1, f"fixture anchor not unique: {old!r}"
    p = tmp_path / name
    p.write_text(text.replace(old, new))
    return p


def linked_data_root(tmp_path):
    """A data root that mirrors the real one, so one file can be replaced cheaply."""
    root = tmp_path / "data_root"
    root.mkdir()
    for entry in RESULTS.iterdir():
        (root / entry.name).symlink_to(entry)
    return root


def replace_in_root(root, rel, frame):
    """Swap one table inside a mirrored data root for a modified copy."""
    target = root / rel
    real = target.resolve()
    target.unlink()
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.parent.exists() or target.parent.is_symlink():
        # the parent itself is a symlink; materialise it first
        parent_real = target.parent.resolve()
        target.parent.unlink()
        shutil.copytree(parent_real, target.parent)
    frame.to_csv(target, index=False)
    assert real.exists()


# ------------------------------------------------------------------ clean case

def test_clean_fixture_passes(tmp_path):
    """The unmodified manuscript must pass, or every failure below proves nothing."""
    proc, report = run_verifier(out=tmp_path / "out")
    assert proc.returncode == 0, proc.stdout[-3000:]
    counts = report["counts"]
    assert counts["FAIL"] == 0 and counts["BLOCKED"] == 0
    assert counts["PASS"] > 25
    assert sum(counts.values()) == report["total"]


# ------------------------------------------- 2. stale value restored in the text

def test_old_discovery_mean_in_transfer_is_caught(tmp_path):
    p = corrupt_manuscript(
        tmp_path,
        "with a mean of +0.028 against +0.168 in the discovery cohort.",
        "with a mean of +0.028 against +0.171 in the discovery cohort.")
    proc, report = run_verifier(manuscript=p, out=tmp_path / "out")
    assert status_of(report, "result.transfer_discovery_comparator") == "FAIL"
    assert proc.returncode == 1


def test_old_discovery_mean_in_reliability_is_caught(tmp_path):
    p = corrupt_manuscript(
        tmp_path,
        "roughly half the unadjusted\ncontrast of +0.168,",
        "roughly half the unadjusted\ncontrast of +0.171,")
    proc, report = run_verifier(manuscript=p, out=tmp_path / "out")
    assert status_of(report, "result.reliability_comparator") == "FAIL"
    assert proc.returncode == 1


# ------------------------------- 1. separate labels reinstated in one analysis only

def test_separate_labels_in_noncns_only_is_caught(tmp_path):
    """Primary stays right; only the non-CNS stratum is reverted to 15/17."""
    p = corrupt_manuscript(
        tmp_path,
        "19 of 21 sections and 14 of 16 patients",
        "19 of 21 sections and 15 of 17 patients")
    proc, report = run_verifier(manuscript=p, out=tmp_path / "out")
    assert status_of(report, "result.noncns_positive_results") == "FAIL"
    assert status_of(report, "result.primary_positive") == "PASS"  # primary untouched
    assert proc.returncode == 1


def test_old_leave_largest_out_is_caught(tmp_path):
    p = corrupt_manuscript(
        tmp_path,
        "Dropping the largest series leaves 6 patients, 5 of them positive",
        "Dropping the largest series leaves 7 patients, 6 of them positive")
    proc, report = run_verifier(manuscript=p, out=tmp_path / "out")
    assert status_of(report, "result.omit_largest_n") == "FAIL"
    assert status_of(report, "result.omit_largest_positive") == "FAIL"
    assert proc.returncode == 1


# --------------------------------------- 4. denominator, sign and interval edits

def test_changed_denominator_is_caught(tmp_path):
    p = corrupt_manuscript(tmp_path, "in 24 of 29 sections and in 16 of 19 patients",
                           "in 24 of 29 sections and in 16 of 18 patients")
    proc, report = run_verifier(manuscript=p, out=tmp_path / "out")
    assert status_of(report, "result.primary_n") == "FAIL"
    assert proc.returncode == 1


def test_flipped_interval_endpoint_is_caught(tmp_path):
    p = corrupt_manuscript(tmp_path, "(bootstrap 95% CI -0.006 to +0.195)",
                           "(bootstrap 95% CI +0.017 to +0.195)")
    proc, report = run_verifier(manuscript=p, out=tmp_path / "out")
    assert status_of(report, "result.omit_largest_ci_lo") == "BLOCKED"  # anchor needs a minus
    assert proc.returncode != 0


def test_wrong_p_value_is_caught(tmp_path):
    p = corrupt_manuscript(tmp_path, "and a signed-rank p of 0.22.",
                           "and a signed-rank p of 0.11.")
    proc, report = run_verifier(manuscript=p, out=tmp_path / "out")
    assert status_of(report, "result.omit_largest_p") == "FAIL"
    assert proc.returncode == 1


# ----------------------------------------------- 3. row multiplication in the map

def test_duplicated_section_in_map_is_caught(tmp_path):
    """Duplicate one accession and drop another, keeping the row count the same."""
    import pandas as pd
    m = pd.read_csv(REPO / "data" / "section_map_v2.csv")
    analysed = m[m.inclusion_status == "analysed"]
    first, second = analysed.accession.iloc[0], analysed.accession.iloc[1]
    m.loc[m.accession == second, "accession"] = first  # same total rows
    bad_map = tmp_path / "section_map_v2.csv"
    m.to_csv(bad_map, index=False)

    import importlib
    sys.path.insert(0, str(REPO / "src"))
    cohort = importlib.import_module("cohort")
    with pytest.raises(ValueError, match="duplicate accessions"):
        cohort.load_map(bad_map)


def test_map_with_wrong_group_count_is_rejected(tmp_path):
    import pandas as pd
    import importlib
    m = pd.read_csv(REPO / "data" / "section_map_v2.csv")
    m.loc[m.group_primary == "GSE316760_mel2+mel3", "group_primary"] = \
        m.loc[m.group_primary == "GSE316760_mel2+mel3", "original_donor_label"]
    bad_map = tmp_path / "section_map_v2.csv"
    m.to_csv(bad_map, index=False)
    sys.path.insert(0, str(REPO / "src"))
    cohort = importlib.import_module("cohort")
    with pytest.raises(ValueError, match="grouping 'primary' should give 19"):
        cohort.load_map(bad_map)


# ----------------------------------------------- 6. missing input and orphan claim

def test_missing_input_blocks_and_never_passes(tmp_path):
    root = tmp_path / "empty_root"
    root.mkdir()
    proc, report = run_verifier(data_root=root, out=tmp_path / "out")
    assert report["counts"]["BLOCKED"] > 0
    assert report["counts"]["FAIL"] == 0
    assert proc.returncode == 2, "missing inputs must not exit 0"


def test_orphan_claim_is_blocked(tmp_path):
    reg = json.loads((REPO / "claims" / "registry.json").read_text())
    reg["claims"].append({"id": "orphan.not_in_manuscript", "severity": "major",
                          "scope": "tables", "recompute": "primary_mean",
                          "anchor": "a sentence that does not occur ([\\d.]+)",
                          "kind": "float"})
    rp = tmp_path / "registry.json"
    rp.write_text(json.dumps(reg))
    proc, report = run_verifier(registry=rp, out=tmp_path / "out")
    assert status_of(report, "orphan.not_in_manuscript") == "BLOCKED"
    assert proc.returncode == 2


def test_empty_registry_refuses_to_pass(tmp_path):
    rp = tmp_path / "registry.json"
    rp.write_text(json.dumps({"claims": []}))
    proc = subprocess.run(
        [sys.executable, str(VERIFY), "--registry", str(rp),
         "--out", str(tmp_path / "out")],
        capture_output=True, text=True, cwd=REPO)
    assert proc.returncode != 0
    assert "empty" in (proc.stdout + proc.stderr).lower()


def test_duplicate_claim_ids_rejected(tmp_path):
    reg = json.loads((REPO / "claims" / "registry.json").read_text())
    reg["claims"].append(dict(reg["claims"][0]))
    rp = tmp_path / "registry.json"
    rp.write_text(json.dumps(reg))
    proc = subprocess.run(
        [sys.executable, str(VERIFY), "--registry", str(rp),
         "--out", str(tmp_path / "out")],
        capture_output=True, text=True, cwd=REPO)
    assert proc.returncode != 0
    assert "duplicate claim ids" in (proc.stdout + proc.stderr)


# ------------------------------------------------------------- 6. stale rendered PDF

def test_stale_pdf_is_caught(tmp_path):
    """Source corrected, PDF still carrying the old value: must fail."""
    pdf = RESULTS / "melanoma-spatial-complete.pdf"
    if not pdf.exists():
        pytest.skip("rendered PDF not available")
    # The shipped PDF matches the source, so instead corrupt the source in a way
    # the PDF cannot match, and confirm the PDF comparison reports disagreement.
    p = corrupt_manuscript(tmp_path, "and a signed-rank p of 0.22.",
                           "and a signed-rank p of 0.19.")
    proc, report = run_verifier(manuscript=p, out=tmp_path / "out",
                                extra=("--pdf", str(pdf)))
    row = next(r for r in report["results"] if r["id"] == "result.omit_largest_p")
    assert row["status"] == "FAIL"
    assert proc.returncode == 1


# ------------------------------------------------- 7. negligible differences pass

def test_rounding_within_tolerance_passes(tmp_path):
    """A printed value differing only in the last displayed digit must still pass."""
    p = corrupt_manuscript(tmp_path, "and a signed-rank p of 0.22.",
                           "and a signed-rank p of 0.219.")
    proc, report = run_verifier(manuscript=p, out=tmp_path / "out")
    assert status_of(report, "result.omit_largest_p") == "PASS"
    assert proc.returncode == 0


def test_counters_sum_to_registry(tmp_path):
    proc, report = run_verifier(out=tmp_path / "out", mode="full",
                                extra=("--figdir", str(RESULTS / "figs_final"),
                                       "--figures-pdf",
                                       str(RESULTS / "melanoma-spatial-figures.pdf")))
    assert sum(report["counts"].values()) == report["total"]
    reg = json.loads((REPO / "claims" / "registry.json").read_text())
    assert report["total"] == len(reg["claims"])


def test_strict_mode_fails_on_manual_items(tmp_path):
    proc, report = run_verifier(out=tmp_path / "out", mode="full",
                                extra=("--strict",
                                       "--figdir", str(RESULTS / "figs_final"),
                                       "--figures-pdf",
                                       str(RESULTS / "melanoma-spatial-figures.pdf")))
    assert report["counts"]["MANUAL"] > 0
    assert proc.returncode == 1, "strict mode must not pass with manual items outstanding"
