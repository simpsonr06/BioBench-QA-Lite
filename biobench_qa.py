import argparse
import json
import re
from datetime import datetime, timezone
from pathlib import Path

DATA = Path(__file__).parent / "data" / "benchmark_tasks.json"
REPORTS_DIR = Path(__file__).parent / "reports"

DEFECT_CATEGORIES = (
    "Scientific inaccuracy",
    "Ambiguous task",
    "Missing context",
    "Incorrect reference answer",
    "Weak scoring rubric",
    "Reproducibility issue",
)

SEVERITY_LEVELS = (
    "Critical",
    "Major",
    "Minor",
    "Informational",
)

_SEVERITY_RANK = {level: idx for idx, level in enumerate(SEVERITY_LEVELS)}

REVIEW_DECISIONS = (
    "APPROVED",
    "APPROVED_WITH_REVISIONS",
    "REJECTED",
    "MANUAL_REVIEW_REQUIRED",
)

_CLINICAL_CONTEXT_KEYWORDS = (
    "healthy",
    "disease",
    "pathogenic",
    "benign",
    "diagnosis",
    "diagnostic",
    "clinical",
    "patient",
    "phenotype",
    "prognosis",
)

_CONTEXT_SPECIFIER_KEYWORDS = (
    "organism",
    "species",
    "reference genome",
    "hg38",
    "grch38",
    "grch37",
    "gene:",
    "transcript",
    "variant",
    "cohort",
    "clinvar",
)

_VAGUE_TASK_PHRASES = (
    "analyse this",
    "analyze this",
    "explain whether",
    "is it healthy",
    "is it good",
    "discuss this",
)


def gc_metrics(sequence):
    """Compute GC count, length, and GC percentage for a DNA sequence."""
    seq = sequence.upper().strip()
    invalid = sorted(set(seq) - set("ACGT"))
    if not seq:
        raise ValueError("Sequence is empty.")
    if invalid:
        raise ValueError(f"Invalid DNA symbols: {invalid}")
    gc = seq.count("G") + seq.count("C")
    return {
        "gc_count": gc,
        "length": len(seq),
        "gc_percent": round(gc / len(seq) * 100, 2),
    }


def _has_deterministic_gc_expected(expected):
    """Return True if expected dict defines numeric GC-content target fields."""
    if not isinstance(expected, dict):
        return False
    required = ("gc_count", "length", "gc_percent")
    return all(
        k in expected
        and isinstance(expected[k], (int, float))
        and not isinstance(expected[k], bool)
        for k in required
    )


def verify_task(task):
    """Run deterministic GC-content verification when task properties support it."""
    expected = task.get("expected")
    sequence = task.get("sequence")

    if task.get("scientific_validity_supported") is False:
        return {
            "status": "REVIEW_REQUIRED",
            "reason": (
                "Task is flagged as lacking scientific validity support; "
                "biological context and a defined reference are required."
            ),
        }

    if isinstance(expected, dict) and expected.get("issue") == "underspecified":
        return {
            "status": "REVIEW_REQUIRED",
            "reason": (
                "Task is underspecified; a biological or clinical judgement "
                "requires domain context and a defined reference."
            ),
        }

    if not _has_deterministic_gc_expected(expected):
        return {
            "status": "REVIEW_REQUIRED",
            "reason": (
                "Task does not define deterministic GC-content expected metrics; "
                "manual scientific verification is required."
            ),
        }

    if not isinstance(sequence, str) or not sequence.strip():
        return {
            "status": "FAIL",
            "error": "Sequence is missing or empty.",
            "expected": expected,
        }

    try:
        actual = gc_metrics(sequence)
    except ValueError as exc:
        return {
            "status": "FAIL",
            "error": str(exc),
            "expected": expected,
        }

    passed = (
        actual["gc_count"] == expected["gc_count"]
        and actual["length"] == expected["length"]
        and actual["gc_percent"] == expected["gc_percent"]
    )
    return {
        "status": "PASS" if passed else "FAIL",
        "actual": actual,
        "expected": expected,
    }


def validate_rubric(task, require_total_points=False):
    """Validate scoring rubric criteria, point values, total points, and granularity."""
    rubric = task.get("rubric")
    declared_total = task.get("total_points", task.get("max_points"))
    issues = []

    if not isinstance(rubric, list) or len(rubric) == 0:
        issues.append("Rubric is missing or empty.")
        return {
            "is_valid": False,
            "has_rubric": False,
            "all_points_valid": False,
            "has_sufficient_granularity": False,
            "criteria_count": 0,
            "valid_criteria_count": 0,
            "calculated_total_points": 0,
            "declared_total_points": declared_total,
            "total_points_matches": (
                False if require_total_points and declared_total is None else None
            ),
            "granularity_note": "Rubric has no criteria.",
            "issues": issues,
        }

    valid_criteria_count = 0
    all_points_valid = True
    calculated_total = 0

    for idx, item in enumerate(rubric, start=1):
        if not isinstance(item, dict):
            issues.append(f"Criterion {idx} is not a structured object.")
            all_points_valid = False
            continue

        criterion_text = item.get("criterion")
        points = item.get("points")
        criterion_ok = isinstance(criterion_text, str) and bool(criterion_text.strip())
        points_ok = (
            isinstance(points, int) and not isinstance(points, bool) and points > 0
        )

        if not criterion_ok:
            issues.append(f"Criterion {idx} is missing a description.")

        if not points_ok:
            all_points_valid = False
            issues.append(
                f"Criterion {idx} has invalid point value ({points!r}); "
                "must be a positive integer."
            )
        else:
            calculated_total += points

        if criterion_ok and points_ok:
            valid_criteria_count += 1

    total_points_matches = None
    if declared_total is None:
        if require_total_points:
            total_points_matches = False
            issues.append("Declared total_points is required but missing.")
    elif (
        not isinstance(declared_total, int)
        or isinstance(declared_total, bool)
        or declared_total <= 0
    ):
        total_points_matches = False
        issues.append(
            f"Declared total_points ({declared_total!r}) must be a positive integer."
        )
    else:
        total_points_matches = declared_total == calculated_total
        if not total_points_matches:
            issues.append(
                f"Declared total_points ({declared_total}) does not match "
                f"sum of criterion points ({calculated_total})."
            )

    has_sufficient_granularity = len(rubric) >= 2
    granularity_note = (
        None
        if has_sufficient_granularity
        else (
            f"Insufficient scoring granularity: rubric has only 1 criterion "
            f"({calculated_total} points), offering no partial-credit breakdown."
        )
    )

    is_valid = (
        len(rubric) > 0
        and valid_criteria_count == len(rubric)
        and all_points_valid
        and (total_points_matches is not False)
        and len(issues) == 0
    )

    return {
        "is_valid": is_valid,
        "has_rubric": True,
        "all_points_valid": all_points_valid,
        "has_sufficient_granularity": has_sufficient_granularity,
        "criteria_count": len(rubric),
        "valid_criteria_count": valid_criteria_count,
        "calculated_total_points": calculated_total,
        "declared_total_points": declared_total,
        "total_points_matches": total_points_matches,
        "granularity_note": granularity_note,
        "issues": issues,
    }


def _make_defect(category, severity, description, why_it_matters, recommendation):
    """Build a structured defect record with validated category and severity."""
    if category not in DEFECT_CATEGORIES:
        raise ValueError(f"Unknown defect category: {category}")
    if severity not in SEVERITY_LEVELS:
        raise ValueError(f"Unknown severity level: {severity}")
    return {
        "category": category,
        "severity": severity,
        "description": description,
        "why_it_matters": why_it_matters,
        "recommendation": recommendation,
    }


def _add_defect_deduped(defects_by_category, defect):
    """Keep at most one defect per category, retaining the highest-severity finding."""
    cat = defect["category"]
    existing = defects_by_category.get(cat)
    if existing is None or _SEVERITY_RANK[defect["severity"]] < _SEVERITY_RANK[existing["severity"]]:
        defects_by_category[cat] = defect


def _extract_percentage(text):
    """Extract the first numeric percentage value from reference answer text."""
    if not isinstance(text, str):
        return None
    match = re.search(r"(-?\d+(?:\.\d+)?)\s*%", text)
    return float(match.group(1)) if match else None


def classify_defects(
    task,
    verification_result=None,
    rubric_validation=None,
    require_total_points=False,
):
    """Classify benchmark task defects without duplicate or overlapping findings."""
    if verification_result is None:
        verification_result = verify_task(task)
    if rubric_validation is None:
        rubric_validation = validate_rubric(
            task, require_total_points=require_total_points
        )

    defects_by_category = {}
    task_text = task.get("task") or ""
    task_lower = task_text.lower()
    sequence = task.get("sequence")
    expected = task.get("expected")
    reference_answer = task.get("reference_answer")

    # 1. Scientific inaccuracy (unsupported scientific conclusion requiring expert adjudication)
    if task.get("scientific_validity_supported") is False:
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Scientific inaccuracy",
                severity="Major",
                description=(
                    "Unsupported scientific conclusion: the supplied biological data "
                    "is insufficient to substantiate the claim and requires expert "
                    "adjudication."
                ),
                why_it_matters=(
                    "An unsupported conclusion cannot be verified as true or false "
                    "without domain context and expert review, risking invalid "
                    "evaluation."
                ),
                recommendation=(
                    "Provide biological evidence (gene, organism, reference, and "
                    "criteria) supporting the conclusion, or route to a human "
                    "subject-matter expert."
                ),
            ),
        )

    # 2. Reproducibility issue (missing, invalid, or mismatched input data)
    if not isinstance(sequence, str) or not sequence.strip():
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Reproducibility issue",
                severity="Critical",
                description="Reproducible input sequence is missing or empty.",
                why_it_matters=(
                    "Without a self-contained input sequence, neither evaluators nor "
                    "models can reproduce the expected output."
                ),
                recommendation=(
                    "Provide a valid, non-empty DNA sequence in 'sequence' matching "
                    "the task prompt."
                ),
            ),
        )
    else:
        try:
            gc_metrics(sequence)
        except ValueError as exc:
            _add_defect_deduped(
                defects_by_category,
                _make_defect(
                    category="Reproducibility issue",
                    severity="Critical",
                    description=f"Input sequence is not valid DNA: {exc}",
                    why_it_matters=(
                        "Invalid DNA symbols prevent deterministic verification and "
                        "cause inconsistent model parsing."
                    ),
                    recommendation=(
                        "Clean 'sequence' so it contains only standard DNA bases "
                        "(A, C, G, T)."
                    ),
                ),
            )
        else:
            if sequence.upper().strip() not in task_text.upper():
                _add_defect_deduped(
                    defects_by_category,
                    _make_defect(
                        category="Reproducibility issue",
                        severity="Major",
                        description=(
                            "The sequence in 'sequence' does not appear in the task "
                            "prompt text."
                        ),
                        why_it_matters=(
                            "If the prompt and structured input diverge, automated "
                            "checks may verify a different sequence than the model sees."
                        ),
                        recommendation=(
                            "Include the exact 'sequence' string verbatim in 'task'."
                        ),
                    ),
                )

    # 3. Incorrect reference answer (demonstrably false / misleading / missing / contradictory)
    if task.get("demonstrably_false_reference") is True:
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Incorrect reference answer",
                severity="Critical",
                description=(
                    "Demonstrably false or dangerously misleading reference answer."
                ),
                why_it_matters=(
                    "A demonstrably false or dangerously misleading reference answer "
                    "directly corrupts evaluation and teaches harmful errors."
                ),
                recommendation=(
                    "Replace 'reference_answer' and 'expected' with a scientifically "
                    "verified, accurate reference."
                ),
            ),
        )
    elif not isinstance(reference_answer, str) or not reference_answer.strip():
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Incorrect reference answer",
                severity="Critical",
                description="Reference answer is missing or empty.",
                why_it_matters=(
                    "Evaluators require a verified reference answer to grade outputs "
                    "consistently."
                ),
                recommendation=(
                    "Add a complete, verified 'reference_answer' matching the task "
                    "requirements."
                ),
            ),
        )
    elif verification_result.get("status") == "FAIL":
        actual = verification_result.get("actual")
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Incorrect reference answer",
                severity="Critical",
                description=(
                    "Demonstrably false reference metrics: expected values "
                    f"({expected}) do not match computed GC metrics ({actual})."
                ),
                why_it_matters=(
                    "A false reference answer penalizes accurate model responses and "
                    "corrupts benchmark scores."
                ),
                recommendation=(
                    "Recompute GC count, length, and GC percentage from the input "
                    "sequence and update 'expected' and 'reference_answer'."
                ),
            ),
        )
    elif _has_deterministic_gc_expected(expected):
        ref_pct = _extract_percentage(reference_answer)
        exp_pct = round(float(expected["gc_percent"]), 2)
        if ref_pct is not None and abs(ref_pct - exp_pct) > 0.01:
            _add_defect_deduped(
                defects_by_category,
                _make_defect(
                    category="Incorrect reference answer",
                    severity="Critical",
                    description=(
                        f"Reference answer ({ref_pct}%) contradicts verified expected "
                        f"gc_percent ({exp_pct}%)."
                    ),
                    why_it_matters=(
                        "Contradictory ground-truth values invalidate automated and "
                        "human grading."
                    ),
                    recommendation=(
                        f"Update 'reference_answer' to match {exp_pct:.2f}%."
                    ),
                ),
            )

    # 4. Weak scoring rubric (single consolidated finding per rubric)
    if not rubric_validation["has_rubric"]:
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Weak scoring rubric",
                severity="Major",
                description="Scoring rubric is missing or contains no criteria.",
                why_it_matters=(
                    "Without a rubric, grading is subjective and cannot be reliably "
                    "reproduced across reviewers."
                ),
                recommendation=(
                    "Add at least two objective, point-weighted criteria covering "
                    "intermediate steps and the final answer."
                ),
            ),
        )
    elif not rubric_validation["all_points_valid"] or any(
        "missing a description" in msg or "not a structured object" in msg
        for msg in rubric_validation["issues"]
    ):
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Weak scoring rubric",
                severity="Major",
                description="; ".join(rubric_validation["issues"]),
                why_it_matters=(
                    "Invalid criterion structures or non-positive point values break "
                    "score aggregation and prevent reliable grading."
                ),
                recommendation=(
                    "Ensure every rubric item has a clear 'criterion' description and "
                    "a positive integer 'points' value."
                ),
            ),
        )
    elif rubric_validation["total_points_matches"] is False:
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Weak scoring rubric",
                severity="Minor",
                description=(
                    f"Declared total_points ({rubric_validation['declared_total_points']}) "
                    f"does not match sum of criterion points "
                    f"({rubric_validation['calculated_total_points']})."
                ),
                why_it_matters=(
                    "Mismatched total points cause normalization errors when "
                    "aggregating benchmark scores."
                ),
                recommendation=(
                    f"Set 'total_points' to {rubric_validation['calculated_total_points']} "
                    "or adjust criterion point weights."
                ),
            ),
        )
    elif not rubric_validation["has_sufficient_granularity"]:
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Weak scoring rubric",
                severity="Minor",
                description=rubric_validation["granularity_note"],
                why_it_matters=(
                    "Single-criterion rubrics conflate distinct reasoning steps and "
                    "reduce inter-annotator agreement."
                ),
                recommendation=(
                    "Split the rubric into 2 or more specific, observable criteria "
                    "with explicit point allocations."
                ),
            ),
        )
    elif rubric_validation["declared_total_points"] is None:
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Weak scoring rubric",
                severity="Informational",
                description=(
                    "Optional improvement: 'total_points' is not explicitly declared; "
                    f"calculated total is {rubric_validation['calculated_total_points']}."
                ),
                why_it_matters=(
                    "Declaring 'total_points' enables explicit arithmetic "
                    "cross-checking during benchmark ingestion."
                ),
                recommendation=(
                    f"Optionally add '\"total_points\": "
                    f"{rubric_validation['calculated_total_points']}' to the task record."
                ),
            ),
        )

    # 5. Missing context (biological/clinical context vs metadata domain)
    is_underspecified = (
        isinstance(expected, dict) and expected.get("issue") == "underspecified"
    )
    has_clinical_claim = any(kw in task_lower for kw in _CLINICAL_CONTEXT_KEYWORDS)
    has_context_specifier = any(
        kw in task_lower for kw in _CONTEXT_SPECIFIER_KEYWORDS
    )
    if is_underspecified or (has_clinical_claim and not has_context_specifier):
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Missing context",
                severity="Major",
                description=(
                    "Task requests a biological or health judgement without organism, "
                    "gene identity, reference genome, or phenotype context."
                ),
                why_it_matters=(
                    "A short nucleotide string cannot support a health or functional "
                    "classification without biological context."
                ),
                recommendation=(
                    "Specify the organism, gene symbol, reference sequence, variant "
                    "coordinates, and clinical/functional definition required."
                ),
            ),
        )
    elif not isinstance(task.get("domain"), str) or not task["domain"].strip():
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Missing context",
                severity="Minor",
                description="Task metadata is missing a biological 'domain' label.",
                why_it_matters=(
                    "Domain labels are needed to route tasks to qualified "
                    "subject-matter reviewers."
                ),
                recommendation=(
                    "Add a specific 'domain' field (e.g., 'Molecular biology / "
                    "sequence analysis')."
                ),
            ),
        )

    # 6. Ambiguous task (unclear prompt instructions or output format, distinct from Missing context)
    if len(task_text.split()) < 8:
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Ambiguous task",
                severity="Major",
                description=(
                    "Task prompt is shorter than 8 words and lacks clear task "
                    "instructions or output format requirements."
                ),
                why_it_matters=(
                    "Underspecified prompts cause inconsistent model interpretations "
                    "and unreliable evaluation."
                ),
                recommendation=(
                    "Rewrite 'task' to specify the input, analytical objective, and "
                    "expected output format."
                ),
            ),
        )
    elif (
        "Missing context" not in defects_by_category
        and any(phrase in task_lower for phrase in _VAGUE_TASK_PHRASES)
    ):
        _add_defect_deduped(
            defects_by_category,
            _make_defect(
                category="Ambiguous task",
                severity="Major",
                description=(
                    "Task prompt uses open-ended phrasing without defining measurable "
                    "evaluation criteria or output structure."
                ),
                why_it_matters=(
                    "Ambiguous directives prevent consistent grading across models "
                    "and human reviewers."
                ),
                recommendation=(
                    "Replace vague instructions with concrete, testable questions "
                    "and explicit output formatting requirements."
                ),
            ),
        )

    return list(defects_by_category.values())


def explain_decision(defects, verification_result):
    """Return final decision and an explicit rationale identifying blocking defects."""
    critical = [d for d in defects if d["severity"] == "Critical"]
    major = [d for d in defects if d["severity"] == "Major"]
    minor = [d for d in defects if d["severity"] == "Minor"]

    if critical:
        summary = "; ".join(f"[{d['category']}] {d['description']}" for d in critical)
        return {
            "decision": "REJECTED",
            "rationale": f"Rejected due to Critical defect(s): {summary}",
            "critical_defects": [d["category"] for d in critical],
            "major_defects": [d["category"] for d in major],
        }

    if major:
        unreliable_categories = {
            "Scientific inaccuracy",
            "Missing context",
            "Ambiguous task",
            "Reproducibility issue",
        }
        blocks_evaluation = (
            verification_result.get("status") == "REVIEW_REQUIRED"
            or any(d["category"] in unreliable_categories for d in major)
        )
        summary = "; ".join(f"[{d['category']}] {d['description']}" for d in major)
        if blocks_evaluation:
            return {
                "decision": "MANUAL_REVIEW_REQUIRED",
                "rationale": (
                    "Manual review required because Major defect(s) prevent reliable "
                    f"automated evaluation: {summary}"
                ),
                "critical_defects": [],
                "major_defects": [d["category"] for d in major],
            }
        return {
            "decision": "APPROVED_WITH_REVISIONS",
            "rationale": (
                "Task remains evaluable, but revisions are required for Major "
                f"defect(s): {summary}"
            ),
            "critical_defects": [],
            "major_defects": [d["category"] for d in major],
        }

    if verification_result.get("status") == "REVIEW_REQUIRED":
        return {
            "decision": "MANUAL_REVIEW_REQUIRED",
            "rationale": (
                "Manual review required: deterministic GC verification does not "
                "apply to this task."
            ),
            "critical_defects": [],
            "major_defects": [],
        }

    if minor:
        summary = "; ".join(f"[{d['category']}] {d['description']}" for d in minor)
        return {
            "decision": "APPROVED_WITH_REVISIONS",
            "rationale": (
                f"Approved with revisions for Minor quality issue(s): {summary}"
            ),
            "critical_defects": [],
            "major_defects": [],
        }

    return {
        "decision": "APPROVED",
        "rationale": (
            "All automated structural, rubric, and deterministic verification checks "
            "passed. Human scientific review remains required for domain validity."
        ),
        "critical_defects": [],
        "major_defects": [],
    }


def determine_decision(defects, verification_result):
    """Determine final review decision string from defect severities and verification."""
    return explain_decision(defects, verification_result)["decision"]


def build_human_review_section(task, defects, verification_result):
    """Distinguish automated checks from scientific judgements requiring humans."""
    judgements_required = [
        "Verify that the biological premise and terminology are scientifically accurate.",
        "Confirm that the reference answer reflects current domain consensus.",
        "Assess whether the scoring rubric weights the most scientifically meaningful steps.",
    ]
    if verification_result.get("status") == "REVIEW_REQUIRED":
        judgements_required.insert(
            0,
            "Adjudicate domain-specific reasoning that cannot be verified by deterministic GC-content rules.",
        )
    if any(d["category"] in ("Ambiguous task", "Missing context") for d in defects):
        judgements_required.append(
            "Determine whether additional biological, clinical, or experimental context is needed."
        )

    return {
        "human_review_required": True,
        "automated_checks_establish_scientific_correctness": False,
        "scientific_review_status": (
            "UNSUPPORTED_CLAIM_FLAGGED"
            if task.get("scientific_validity_supported") is False
            else "PENDING_HUMAN_EXPERT_REVIEW"
        ),
        "scope_note": (
            "Automated checks only evaluate schema completeness, rubric arithmetic, "
            "DNA symbol validity, and simple deterministic GC-content calculations. "
            "They do not establish scientific correctness or clinical validity."
        ),
        "judgements_required": judgements_required,
    }


def quality_review(task, require_total_points=False):
    """Run structured quality review with separated quality dimensions and explainable decision."""
    verification_result = verify_task(task)
    rubric_validation = validate_rubric(
        task, require_total_points=require_total_points
    )
    defects = classify_defects(
        task,
        verification_result=verification_result,
        rubric_validation=rubric_validation,
        require_total_points=require_total_points,
    )
    decision_info = explain_decision(defects, verification_result)
    human_review = build_human_review_section(task, defects, verification_result)

    checks = {
        "has_task_id": bool(task.get("id")),
        "has_domain": bool(task.get("domain")),
        "clear_task_statement": len((task.get("task") or "").split()) >= 8,
        "has_reference_answer": bool(task.get("reference_answer")),
        "has_scoring_rubric": rubric_validation["has_rubric"],
        "rubric_has_valid_points": rubric_validation["all_points_valid"],
        "has_reproducible_input": bool(task.get("sequence")),
    }
    structural_completeness_score = round(sum(checks.values()) / len(checks) * 100)

    quality_dimensions = {
        "structural_completeness_score": structural_completeness_score,
        "structural_score_scope": (
            "Schema and field completeness only; does not measure scientific correctness."
        ),
        "rubric_validity": {
            "is_valid": rubric_validation["is_valid"],
            "has_sufficient_granularity": rubric_validation["has_sufficient_granularity"],
            "calculated_total_points": rubric_validation["calculated_total_points"],
            "total_points_matches": rubric_validation["total_points_matches"],
        },
        "reference_verification_status": verification_result["status"],
        "scientific_review_status": human_review["scientific_review_status"],
    }

    flags = [f"[{d['severity']}] {d['category']}: {d['description']}" for d in defects]

    return {
        "id": task.get("id"),
        "decision": decision_info["decision"],
        "decision_explanation": decision_info,
        "structural_completeness_score": structural_completeness_score,
        "quality_dimensions": quality_dimensions,
        "automated_checks": checks,
        "checks": checks,
        "rubric_validation": rubric_validation,
        "defects": defects,
        "flags": flags,
        "human_review_required": human_review["human_review_required"],
        "human_review": human_review,
    }


def generate_task_report(task, output_dir=REPORTS_DIR):
    """Generate and save a structured JSON review report for a single task."""
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    review = quality_review(task)
    verification = verify_task(task)

    report = {
        "task_id": task.get("id"),
        "domain": task.get("domain"),
        "task": task.get("task"),
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "final_decision": review["decision"],
        "decision_explanation": review["decision_explanation"],
        "quality_dimensions": review["quality_dimensions"],
        "automated_checks": {
            "structural_checks": review["automated_checks"],
            "rubric_validation": review["rubric_validation"],
            "reference_verification": verification,
        },
        "defects": review["defects"],
        "human_review": review["human_review"],
        "review_notes": task.get("review_notes"),
    }

    safe_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(task.get("id") or "unknown"))
    report_file = output_path / f"{safe_id}.json"
    report_file.write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report_file


def generate_all_reports(tasks, output_dir=REPORTS_DIR):
    """Generate JSON review reports for all tasks and return the written file paths."""
    return [generate_task_report(task, output_dir=output_dir) for task in tasks]


def format_task_output(task):
    """Format a readable terminal summary for a single benchmark task."""
    review = quality_review(task)
    verification = verify_task(task)
    lines = [
        "",
        "=" * 68,
        f"{task.get('id')} - {task.get('domain')}",
        task.get("task", ""),
        "",
        f"FINAL DECISION: {review['decision']}",
        f"RATIONALE: {review['decision_explanation']['rationale']}",
        "",
        "QUALITY DIMENSIONS (SEPARATED)",
        json.dumps(review["quality_dimensions"], indent=2),
        "",
        "RUBRIC VALIDATION",
        json.dumps(review["rubric_validation"], indent=2),
        "",
        "DEFECTS & RECOMMENDATIONS",
        json.dumps(review["defects"], indent=2),
        "",
        "HUMAN REVIEW DISTINCTION",
        json.dumps(review["human_review"], indent=2),
        "",
        "REFERENCE VERIFICATION",
        json.dumps(verification, indent=2),
    ]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description="BioBench-QA Lite benchmark review demo")
    parser.add_argument("--task", help="Task ID, e.g. BIO-001")
    parser.add_argument(
        "--reports-dir",
        default=str(REPORTS_DIR),
        help="Directory to write structured JSON review reports",
    )
    parser.add_argument(
        "--no-reports",
        action="store_true",
        help="Skip writing JSON review reports to disk",
    )
    args = parser.parse_args()

    tasks = json.loads(DATA.read_text(encoding="utf-8"))
    selected = [t for t in tasks if not args.task or t["id"] == args.task]
    if not selected:
        raise SystemExit("No matching task ID.")

    for task in selected:
        print(format_task_output(task))

    if not args.no_reports:
        written = generate_all_reports(selected, output_dir=Path(args.reports_dir))
        print(f"\nSaved {len(written)} JSON report(s) to: {Path(args.reports_dir)}")


if __name__ == "__main__":
    main()
