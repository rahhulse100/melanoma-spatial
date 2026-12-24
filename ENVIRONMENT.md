# Environment the current results were produced in

Recorded from the machine that generated the tables and the verification report
on 2026-12-24.

| Component | Version |
|---|---|
| Python | 3.13.18 (x86_64) |
| numpy | 2.5.3 |
| pandas | 3.0.5 |
| scipy | 1.18.1 |
| pytest | 9.1.1 |

`scipy.stats.wilcoxon` takes the exact selector as `method=` at this version; it
was `mode=` before 1.9. `src/cohort.py` accepts either, so the verifier runs on
both, but only the version above has been exercised here.

The PDF comparison shells out to `pdftotext` (poppler). If it is absent the
verifier still runs and simply does not compare against the rendered PDF; it
says so rather than counting the comparison as agreement.

The analysis pipelines under `src/` additionally need scanpy and anndata. The
verifier does not import them, so the fast path does not pull in that stack.
This is not yet a validated lock file: the floors in `requirements-verify.txt`
are declared minimums, and no clean-environment resolution has been tested
against them. Treat the table above as the environment of record and the floors
as untested.
