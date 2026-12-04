# BioBench-QA Lite
A Python prototype for computational life-sciences benchmark quality review.

## What it demonstrates
- **Separated quality dimensions**:
  - `structural_completeness_score` (schema/field completeness only, never presented as an overall scientific quality score)
  - `rubric_validity` (positive integer criterion points, total-point consistency, and scoring granularity)
  - `reference_verification_status` (`PASS`, `FAIL`, or `REVIEW_REQUIRED` for deterministic GC-content tasks)
  - `scientific_review_status` (`PENDING_HUMAN_EXPERT_REVIEW` or `UNSUPPORTED_CLAIM_FLAGGED`)
- **Deduplicated defect classification** across `Scientific inaccuracy`, `Ambiguous task`, `Missing context`, `Incorrect reference answer`, `Weak scoring rubric`, and `Reproducibility issue`.
- **Calibrated severity levels**:
  - `Critical`: demonstrably false or dangerously misleading reference answer (or missing/invalid reproducible input) -> `REJECTED`
  - `Major`: unsupported scientific conclusion requiring expert adjudication, missing biological context, or ambiguity preventing reliable evaluation -> `MANUAL_REVIEW_REQUIRED` (or `APPROVED_WITH_REVISIONS` if still evaluable)
  - `Minor`: correctable task-quality issue (e.g., insufficient single-criterion rubric granularity or `total_points` mismatch)
  - `Informational`: optional improvement (e.g., omitted `total_points` when not explicitly required)
- **Explainable final decisions** (`APPROVED`, `APPROVED_WITH_REVISIONS`, `REJECTED`, `MANUAL_REVIEW_REQUIRED`) with explicit rationales identifying blocking defects, derived from task properties rather than hardcoded task IDs.
- **Structured JSON reports** saved per task under `reports/`.
- **Unit tests** using Python's standard library `unittest`.

## Important limitations
This is an educational prototype, not a validated scientific benchmark platform. Automated checks only evaluate schema completeness, rubric arithmetic, DNA symbol validity, and simple deterministic GC-content calculations. **Automated checks do not establish scientific correctness.** Human subject-matter review remains necessary.

## Run on Windows
1. Install Python 3.10+.
2. Open PowerShell in the project folder.
3. Run:

```powershell
python biobench_qa.py
python biobench_qa.py --task BIO-003
python biobench_qa.py --no-reports
python -m unittest -v
```

No third-party packages are required (Python standard library only).
