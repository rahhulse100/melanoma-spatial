#!/usr/bin/env python3
"""Verify the manuscript's numerical claims against independently recomputed values.

    python verify_manuscript.py
    python verify_manuscript.py --mode tables --pdf melanoma-spatial-complete.pdf
    python verify_manuscript.py --mode figures
    python verify_manuscript.py --mode full --data-root PATH --strict
    python -m pytest -q

For each claim in claims/registry.json the verifier reads the published value out
of the manuscript with that claim's anchor, recomputes the same quantity from
source tables with src/recompute.py, and compares the two. The two values come
from different places by construction, so a claim cannot pass by being compared
with itself.

Statuses are reported separately and always sum to the registry total:

  PASS     recomputed and published agree within the claim's tolerance
  FAIL     they disagree
  SKIP     outside the requested mode
  BLOCKED  a required input or anchor is missing, so nothing could be checked
  MANUAL   needs a human; never counted as evidence of correctness

Exit codes: 0 success for the requested scope, 1 any FAIL, 2 anything BLOCKED,
3 nothing executed. --strict additionally fails on SKIP and MANUAL. A missing
file, an empty registry, an exception or zero executed checks can never produce
a success.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import pathlib
import re
import subprocess
import sys
import unicodedata

REPO = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / "src"))

try:
    import recompute as RC  # noqa: E402
    from recompute import MissingInput  # noqa: E402
except ImportError as _exc:  # a missing dependency should say so, not traceback
    _name = getattr(_exc, "name", None) or str(_exc)
    sys.exit(
        f"cannot start: required package {_name!r} is not installed.\n"
        f"  Install the verification dependencies:\n"
        f"      pip install -r {REPO / 'requirements-verify.txt'}\n"
        f"  or, with conda:\n"
        f"      conda install -y numpy pandas scipy pytest\n"
        f"  Versions the current results were produced with are in "
        f"{REPO / 'ENVIRONMENT.md'}.")

# The tables the table checks need are small and derived from public GEO data, so
# they ship with the repository and are the default root. A clone therefore
# verifies with no arguments and no external data.
SHIPPED_DATA = REPO / "verification_data"
DEFAULT_DATA_ROOT = SHIPPED_DATA if SHIPPED_DATA.is_dir() else REPO.parent / "results"


def _find_manuscript() -> pathlib.Path:
    """The manuscript source is not in the repository; look where it usually is."""
    for cand in (REPO / "manuscript" / "manuscript.md",
                 REPO.parent / "results" / "manuscript.md",
                 pathlib.Path.home() / "Documents" / "manuscript.md"):
        if cand.exists():
            return cand
    return REPO / "manuscript" / "manuscript.md"  # reported as missing, with the path


DEFAULT_MANUSCRIPT = _find_manuscript()
DEFAULT_FIGDIR = REPO.parent / "results" / "figs_final"

WORD_INT = {"one": 1, "two": 2, "three": 3, "four": 4, "five": 5, "six": 6,
            "seven": 7, "eight": 8, "nine": 9, "ten": 10, "eleven": 11,
            "twelve": 12, "thirteen": 13, "fourteen": 14, "fifteen": 15,
            "sixteen": 16, "seventeen": 17, "eighteen": 18, "nineteen": 19,
            "twenty": 20, "Eight": 8, "Five": 5, "Four": 4, "Six": 6}

SUPER = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")


def parse_value(raw: str, kind: str):
    """Turn the printed form into a number, honouring the manuscript's notation."""
    raw = raw.strip()
    if kind == "int":
        return int(raw)
    if kind == "word_int":
        if raw.isdigit():
            return int(raw)
        key = raw.lower()
        if key not in {k.lower() for k in WORD_INT}:
            raise ValueError(f"not a number word: {raw!r}")
        return {k.lower(): v for k, v in WORD_INT.items()}[key]
    if kind == "float":
        return float(raw)
    if kind == "percent":
        return float(raw) / 100.0
    if kind == "sci":
        # e.g. "5.2 × 10⁻⁴" or "1.0 x 10^-3". NFKC turns superscript digits into
        # ASCII but maps the superscript minus to U+2212, so normalise dashes too.
        norm = unicodedata.normalize("NFKC", raw).translate(SUPER)
        norm = re.sub(r"[\u2010-\u2015\u2212\u02d7]", "-", norm)
        m = re.match(r"\s*([\d.]+)\s*[×x*]\s*10\s*\^?\s*(-?\d+)\s*$", norm)
        if not m:
            raise ValueError(f"cannot parse scientific notation: {raw!r}")
        return float(m.group(1)) * (10.0 ** int(m.group(2)))
    raise ValueError(f"unknown kind {kind!r}")


def compare(published, computed, claim) -> tuple[bool, str]:
    kind = claim.get("kind", "float")
    if kind in ("int", "word_int"):
        return published == computed, "exact"
    tol_abs = claim.get("tol_abs")
    tol_rel = claim.get("tol_rel")
    if tol_abs is None and tol_rel is None:
        tol_abs = 0.0005
    if tol_abs is not None and abs(published - computed) <= tol_abs:
        return True, f"abs<={tol_abs}"
    if tol_rel is not None and computed != 0 and \
            abs(published - computed) / abs(computed) <= tol_rel:
        return True, f"rel<={tol_rel}"
    return False, f"abs={tol_abs} rel={tol_rel}"


def load_registry(path: pathlib.Path) -> list[dict]:
    if not path.exists():
        raise SystemExit(f"registry not found: {path}")
    reg = json.loads(path.read_text())
    claims = reg.get("claims", [])
    if not claims:
        raise SystemExit("registry is empty; refusing to report success")
    ids = [c["id"] for c in claims]
    dupes = {i for i in ids if ids.count(i) > 1}
    if dupes:
        raise SystemExit(f"duplicate claim ids in registry: {sorted(dupes)}")
    return claims


def pdf_text(pdf: pathlib.Path) -> tuple[str, str] | None:
    """Return two readings of the rendered PDF.

    Typesetting breaks words across lines and columns, so one collapsed reading
    is not enough: a claim whose sentence happens to straddle a line break would
    look absent when it is present. The second reading rejoins words split at a
    line-ending hyphen. An anchor is looked for in both.
    """
    if not pdf.exists():
        return None
    try:
        out = subprocess.run(["pdftotext", str(pdf), "-"],
                             capture_output=True, text=True, check=True)
    except (OSError, subprocess.CalledProcessError):
        return None
    raw = out.stdout
    collapsed = " ".join(raw.split())
    dehyphenated = " ".join(re.sub(r"-\n\s*", "", raw).split())
    return collapsed, dehyphenated


def strip_markdown(text: str) -> str:
    """Remove emphasis and code markers so one anchor serves source and PDF alike."""
    text = re.sub(r"\*\*|\*|`", "", text)
    return " ".join(text.split())


def check_figures(figdir: pathlib.Path, figpdf: pathlib.Path) -> list[dict]:
    """Deck integrity: eight distinct images, and each page's legend matching its number."""
    rows = []
    files = [figdir / f"Figure{n}.png" for n in range(1, 9)]
    missing = [f.name for f in files if not f.exists()]
    if missing:
        rows.append({"id": "figure.deck_images_distinct", "status": "BLOCKED",
                     "reason": f"missing deck files: {missing}"})
    else:
        digests = {}
        for f in files:
            digests.setdefault(hashlib.md5(f.read_bytes()).hexdigest(), []).append(f.name)
        repeats = {k: v for k, v in digests.items() if len(v) > 1}
        rows.append({
            "id": "figure.deck_images_distinct",
            "status": "PASS" if not repeats else "FAIL",
            "published": "8 distinct", "computed": f"{len(digests)} distinct",
            "reason": "" if not repeats else f"identical images: {list(repeats.values())}"})

    if not figpdf.exists():
        rows.append({"id": "figure.caption_image_match", "status": "BLOCKED",
                     "reason": f"figures PDF not found: {figpdf}"})
        return rows
    bad = []
    for page in range(1, 9):
        try:
            out = subprocess.run(["pdftotext", "-f", str(page), "-l", str(page),
                                  str(figpdf), "-"], capture_output=True, text=True, check=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            rows.append({"id": "figure.caption_image_match", "status": "BLOCKED",
                         "reason": f"pdftotext failed: {exc}"})
            return rows
        m = re.search(r"FIGURE (\d)", out.stdout)
        if not m or int(m.group(1)) != page:
            bad.append(f"page {page} carries legend {m.group(1) if m else 'none'}")
    rows.append({"id": "figure.caption_image_match",
                 "status": "PASS" if not bad else "FAIL",
                 "published": "legend n on page n", "computed": "mismatch" if bad else "in order",
                 "reason": "; ".join(bad)})
    return rows


def run(args) -> int:
    claims = load_registry(args.registry)
    src = pathlib.Path(args.manuscript)
    if not src.exists():
        print(f"manuscript source not found: {src}\n"
              f"  The manuscript is not kept in this repository. Pass its path:\n"
              f"      python verify_manuscript.py --manuscript /path/to/manuscript.md",
              file=sys.stderr)
        return 2
    flat = strip_markdown(src.read_text())
    pdfvariants = pdf_text(pathlib.Path(args.pdf)) if args.pdf else None

    want = {"tables": {"tables"}, "figures": {"figures"},
            "full": {"tables", "figures", "full"}}[args.mode]

    # Figure claims are resolved by check_figures, so hold them out of the main
    # loop entirely; otherwise a claim could be counted twice and the status
    # totals would no longer sum to the registry.
    figure_claims = [c for c in claims if c.get("recompute") == "__figures__"]
    text_claims = [c for c in claims if c.get("recompute") != "__figures__"]

    results = []
    for claim in text_claims:
        cid, scope = claim["id"], claim.get("scope", "tables")
        row = {"id": cid, "section": claim.get("section", ""), "severity":
               claim.get("severity", "major"), "scope": scope,
               "published": "", "computed": "", "delta": "", "tolerance": "",
               "status": "", "pdf": "", "reason": claim.get("note", "")}

        if scope == "manual":
            row["status"] = "MANUAL"
            results.append(row); continue
        if scope not in want:
            row["status"] = "SKIP"
            row["reason"] = f"outside requested mode {args.mode!r}"
            results.append(row); continue

        fn = getattr(RC, claim["recompute"], None)
        if fn is None:
            row["status"] = "BLOCKED"
            row["reason"] = f"no recompute function {claim['recompute']!r}"
            results.append(row); continue
        try:
            computed = fn(args.data_root)
        except MissingInput as exc:
            row["status"] = "BLOCKED"; row["reason"] = f"missing input: {exc}"
            results.append(row); continue
        except Exception as exc:  # a crash is never a pass
            row["status"] = "BLOCKED"; row["reason"] = f"{type(exc).__name__}: {exc}"
            results.append(row); continue
        row["computed"] = computed

        if "constant" in claim:
            ok = computed == claim["constant"]
            row["published"] = claim["constant"]
            row["status"] = "PASS" if ok else "FAIL"
            row["tolerance"] = "exact"
            if not ok:
                row["reason"] = f"expected {claim['constant']}, derived {computed}"
            results.append(row); continue

        anchor = claim.get("anchor")
        if not anchor:
            row["status"] = "BLOCKED"; row["reason"] = "claim has neither anchor nor constant"
            results.append(row); continue
        m = re.search(anchor, flat)
        if not m:
            row["status"] = "BLOCKED"
            row["reason"] = "anchor did not match the manuscript source"
            results.append(row); continue
        try:
            published = parse_value(m.group(1), claim.get("kind", "float"))
        except ValueError as exc:
            row["status"] = "BLOCKED"; row["reason"] = str(exc)
            results.append(row); continue
        row["published"] = published

        ok, tol = compare(published, computed, claim)
        row["tolerance"] = tol
        try:
            row["delta"] = float(published) - float(computed)
        except (TypeError, ValueError):
            row["delta"] = ""
        row["status"] = "PASS" if ok else "FAIL"
        if not ok:
            row["reason"] = f"published {published} against recomputed {computed}"

        # The rendered PDF must say the same thing as the source. If the anchor
        # cannot be located in either reading of the PDF the check is recorded
        # as blocked for that claim rather than silently treated as agreement.
        if pdfvariants is not None:
            hit = None
            for variant in pdfvariants:
                hit = re.search(anchor, variant)
                if hit:
                    break
            if hit is None:
                row["pdf"] = "BLOCKED"
                row["reason"] = (row["reason"] + "; " if row["reason"] else "") + \
                    "anchor not locatable in the rendered PDF"
            else:
                try:
                    pdf_val = parse_value(hit.group(1), claim.get("kind", "float"))
                    same, _ = compare(pdf_val, computed, claim)
                except ValueError:
                    same = False
                row["pdf"] = "PASS" if same else "FAIL"
                if not same:
                    row["status"] = "FAIL"
                    row["reason"] = (f"source agrees but the rendered PDF prints "
                                     f"{hit.group(1)!r}; stale PDF")
        results.append(row)

    if figure_claims:
        if "figures" in want:
            figrows = {r["id"]: r for r in check_figures(
                pathlib.Path(args.figdir), pathlib.Path(args.figures_pdf))}
        else:
            figrows = {}
        for claim in figure_claims:
            fr = figrows.get(claim["id"])
            if fr is None:
                results.append({"id": claim["id"], "section": "figures",
                                "severity": "critical", "scope": "figures",
                                "published": "", "computed": "", "delta": "",
                                "tolerance": "", "status": "SKIP", "pdf": "",
                                "reason": f"outside requested mode {args.mode!r}"})
            else:
                results.append({"id": fr["id"], "section": "figures",
                                "severity": "critical", "scope": "figures",
                                "published": fr.get("published", ""),
                                "computed": fr.get("computed", ""), "delta": "",
                                "tolerance": "exact", "status": fr["status"],
                                "pdf": "", "reason": fr.get("reason", "")})

    counts = {s: sum(1 for r in results if r["status"] == s)
              for s in ("PASS", "FAIL", "SKIP", "BLOCKED", "MANUAL")}
    total = sum(counts.values())

    width = max(len(r["id"]) for r in results) + 2
    print(f"\nmanuscript : {src}")
    print(f"data root  : {args.data_root}")
    print(f"pdf        : {args.pdf if pdfvariants is not None else '(not compared)'}")
    print(f"mode       : {args.mode}{'  strict' if args.strict else ''}\n")
    for r in sorted(results, key=lambda r: ("PASS SKIP MANUAL BLOCKED FAIL".split()
                                            .index(r["status"]), r["id"])):
        line = f"  {r['status']:<8}{r['id']:<{width}}"
        if r["status"] in ("PASS", "FAIL"):
            line += f"published={r['published']!s:<14} recomputed={r['computed']!s:<22}"
        if r["reason"] and r["status"] != "PASS":
            line += f" {r['reason']}"
        print(line)

    print(f"\n  {'PASS':<8}{counts['PASS']}")
    print(f"  {'FAIL':<8}{counts['FAIL']}")
    print(f"  {'SKIP':<8}{counts['SKIP']}")
    print(f"  {'BLOCKED':<8}{counts['BLOCKED']}")
    print(f"  {'MANUAL':<8}{counts['MANUAL']}")
    print(f"  {'total':<8}{total}   registry holds {len(claims)} claims")
    if total != len(claims):
        print("\n  status counts do not sum to the registry; refusing to report success")
        return 3
    if pdfvariants is not None:
        pdf_counts = {s: sum(1 for r in results if r.get("pdf") == s)
                      for s in ("PASS", "FAIL", "BLOCKED")}
        print(f"\n  rendered PDF agrees on {pdf_counts['PASS']} claims, "
              f"disagrees on {pdf_counts['FAIL']}, "
              f"not locatable for {pdf_counts['BLOCKED']}")
    tested = counts["PASS"] + counts["FAIL"]
    print(f"\n  {tested} of {total} claims were actually tested "
          f"({100.0 * tested / total:.0f}%); the rest were skipped, blocked or manual.")
    if counts["MANUAL"]:
        print("  MANUAL items are not evidence of correctness.")

    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "verification.json").write_text(json.dumps(
        {"mode": args.mode, "strict": args.strict, "manuscript": str(src),
         "counts": counts, "total": total, "results": results}, indent=2, default=str))
    with (args.out / "verification.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(results[0].keys()))
        w.writeheader(); w.writerows(results)
    print(f"\n  wrote {args.out/'verification.json'} and {args.out/'verification.csv'}")

    if tested == 0:
        print("\n  nothing was executed; refusing to report success"); return 3
    if counts["FAIL"]:
        return 1
    if counts["BLOCKED"]:
        return 2
    if args.strict and (counts["SKIP"] or counts["MANUAL"]):
        print("\n  strict mode: skipped or manual items present"); return 1
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--mode", choices=["tables", "figures", "full"], default="tables")
    p.add_argument("--manuscript", default=str(DEFAULT_MANUSCRIPT))
    p.add_argument("--pdf", default=None, help="rendered PDF to compare against the source")
    p.add_argument("--figures-pdf", default=str(DEFAULT_DATA_ROOT / "melanoma-spatial-figures.pdf"))
    p.add_argument("--figdir", default=str(DEFAULT_FIGDIR))
    p.add_argument("--data-root", default=str(DEFAULT_DATA_ROOT))
    p.add_argument("--registry", type=pathlib.Path, default=REPO / "claims" / "registry.json")
    p.add_argument("--out", type=pathlib.Path, default=REPO / "verification")
    p.add_argument("--strict", action="store_true")
    args = p.parse_args(argv)
    return run(args)


if __name__ == "__main__":
    raise SystemExit(main())
