import copy
import json
import tempfile
import unittest
from pathlib import Path

from biobench_qa import (
    DATA,
    DEFECT_CATEGORIES,
    REVIEW_DECISIONS,
    SEVERITY_LEVELS,
    format_task_output,
    gc_metrics,
    generate_all_reports,
    generate_task_report,
    quality_review,
    validate_rubric,
    verify_task,
)


def _valid_task(task_id="TEST-001"):
    return {
        "id": task_id,
        "domain": "Molecular biology / sequence analysis",
        "task": "Calculate the GC percentage of the DNA sequence ATGCGCGTA. Report the percentage to two decimal places.",
        "sequence": "ATGCGCGTA",
        "reference_answer": "55.56%",
        "total_points": 6,
        "rubric": [
            {"criterion": "Uses only A, C, G and T bases", "points": 1},
            {"criterion": "Counts G and C bases correctly (5 of 9)", "points": 2},
            {"criterion": "Calculates (G+C)/length * 100", "points": 2},
            {"criterion": "Rounds to two decimal places", "points": 1},
        ],
        "expected": {"gc_count": 5, "length": 9, "gc_percent": 55.56},
    }


class BioBenchTests(unittest.TestCase):
    # --- Existing tests (preserved) ---
    def test_gc_percentage_known_sequence(self):
        self.assertEqual(
            gc_metrics("ATGCGCGTA"), {"gc_count": 5, "length": 9, "gc_percent": 55.56}
        )

    def test_rejects_invalid_symbols(self):
        with self.assertRaises(ValueError):
            gc_metrics("ATGX")

    def test_reference_verification_passes(self):
        tasks = json.loads(DATA.read_text(encoding="utf-8"))
        self.assertEqual(verify_task(tasks[0])["status"], "PASS")

    def test_underspecified_task_is_flagged(self):
        tasks = json.loads(DATA.read_text(encoding="utf-8"))
        result = verify_task(tasks[2])
        self.assertEqual(result["status"], "REVIEW_REQUIRED")
        self.assertTrue(quality_review(tasks[2])["human_review_required"])

    # --- Duplicate defect suppression & category distinction ---
    def test_duplicate_defect_suppression_and_category_distinction(self):
        tasks = json.loads(DATA.read_text(encoding="utf-8"))
        review_bio3 = quality_review(tasks[2])
        categories = [d["category"] for d in review_bio3["defects"]]

        # No duplicate categories
        self.assertEqual(len(categories), len(set(categories)))

        # Unsupported scientific conclusion + missing context + single-criterion rubric
        # without overlapping Ambiguous task or duplicate Weak scoring rubric
        self.assertIn("Scientific inaccuracy", categories)
        self.assertIn("Missing context", categories)
        self.assertIn("Weak scoring rubric", categories)
        self.assertNotIn("Incorrect reference answer", categories)
        self.assertNotIn("Ambiguous task", categories)

        # Demonstrably false reference answer is classified as Incorrect reference answer
        false_ref_task = _valid_task("SYN-FALSE-REF")
        false_ref_task["expected"] = {"gc_count": 1, "length": 9, "gc_percent": 11.11}
        false_ref_task["reference_answer"] = "11.11%"
        review_false = quality_review(false_ref_task)
        cats_false = [d["category"] for d in review_false["defects"]]
        self.assertIn("Incorrect reference answer", cats_false)
        self.assertNotIn("Scientific inaccuracy", cats_false)

        # Ambiguous prompt without biological-context keywords triggers Ambiguous task
        ambiguous_task = _valid_task("SYN-AMBIG")
        ambiguous_task["task"] = "Compute ATGCGCGTA."
        review_ambig = quality_review(ambiguous_task)
        cats_ambig = [d["category"] for d in review_ambig["defects"]]
        self.assertIn("Ambiguous task", cats_ambig)
        self.assertNotIn("Missing context", cats_ambig)

    # --- Severity calibration ---
    def test_severity_calibration(self):
        # Critical: demonstrably false reference answer
        false_ref_task = _valid_task("SEV-CRIT")
        false_ref_task["expected"] = {"gc_count": 0, "length": 9, "gc_percent": 0.0}
        res_crit = quality_review(false_ref_task)
        crit_defects = {d["category"]: d["severity"] for d in res_crit["defects"]}
        self.assertEqual(crit_defects["Incorrect reference answer"], "Critical")

        # Major: missing context / ambiguity preventing reliable evaluation
        context_task = _valid_task("SEV-MAJ")
        context_task["task"] = "Is ATGCGCGTA a healthy gene sequence?"
        context_task["expected"] = {"issue": "underspecified"}
        res_maj = quality_review(context_task)
        maj_defects = {d["category"]: d["severity"] for d in res_maj["defects"]}
        self.assertEqual(maj_defects["Missing context"], "Major")

        # Minor: correctable task-quality issue (single-criterion granularity)
        minor_task = _valid_task("SEV-MIN")
        minor_task["rubric"] = [{"criterion": "Computes GC percentage", "points": 5}]
        del minor_task["total_points"]
        res_min = quality_review(minor_task)
        min_defects = {d["category"]: d["severity"] for d in res_min["defects"]}
        self.assertEqual(min_defects["Weak scoring rubric"], "Minor")

        # Informational: optional improvement (omitted total_points on valid multi-criterion rubric)
        info_task = _valid_task("SEV-INFO")
        del info_task["total_points"]
        res_info = quality_review(info_task)
        info_defects = {d["category"]: d["severity"] for d in res_info["defects"]}
        self.assertEqual(info_defects["Weak scoring rubric"], "Informational")

        for review in (res_crit, res_maj, res_min, res_info):
            for defect in review["defects"]:
                self.assertIn(defect["category"], DEFECT_CATEGORIES)
                self.assertIn(defect["severity"], SEVERITY_LEVELS)
                self.assertTrue(defect["description"].strip())
                self.assertTrue(defect["why_it_matters"].strip())
                self.assertTrue(defect["recommendation"].strip())

    # --- Missing total_points & consistent rubric validation ---
    def test_missing_total_points_and_single_criterion_consistency(self):
        # Missing total_points is informational by default and rubric remains valid
        no_total = _valid_task("RUB-NO-TOTAL")
        del no_total["total_points"]
        rv_default = validate_rubric(no_total)
        self.assertTrue(rv_default["is_valid"])
        self.assertIsNone(rv_default["total_points_matches"])
        review_default = quality_review(no_total)
        self.assertEqual(review_default["decision"], "APPROVED")
        self.assertEqual(review_default["defects"][0]["severity"], "Informational")

        # When explicitly required, missing total_points fails validation
        rv_required = validate_rubric(no_total, require_total_points=True)
        self.assertFalse(rv_required["is_valid"])
        self.assertFalse(rv_required["total_points_matches"])
        review_required = quality_review(no_total, require_total_points=True)
        self.assertEqual(review_required["decision"], "APPROVED_WITH_REVISIONS")

        # Single-criterion rubric: points are structurally valid, granularity is flagged without contradiction
        single_crit = _valid_task("RUB-SINGLE")
        single_crit["rubric"] = [{"criterion": "Calculates GC percentage", "points": 5}]
        del single_crit["total_points"]
        rv_single = validate_rubric(single_crit)
        self.assertTrue(rv_single["is_valid"])
        self.assertTrue(rv_single["all_points_valid"])
        self.assertFalse(rv_single["has_sufficient_granularity"])
        review_single = quality_review(single_crit)
        rubric_defects = [
            d for d in review_single["defects"] if d["category"] == "Weak scoring rubric"
        ]
        self.assertEqual(len(rubric_defects), 1)
        self.assertEqual(rubric_defects[0]["severity"], "Minor")
        self.assertIn("granularity", rubric_defects[0]["description"].lower())

    # --- Structural score vs scientific validity ---
    def test_structural_score_separated_from_scientific_validity(self):
        tasks = json.loads(DATA.read_text(encoding="utf-8"))
        review_bio3 = quality_review(tasks[2])

        self.assertNotIn("quality_check_score", review_bio3)
        dims = review_bio3["quality_dimensions"]
        self.assertIn("structural_completeness_score", dims)
        self.assertIn("rubric_validity", dims)
        self.assertIn("reference_verification_status", dims)
        self.assertIn("scientific_review_status", dims)
        self.assertIn("does not measure scientific correctness", dims["structural_score_scope"].lower())

        # BIO-003 has all structural fields (100% structural completeness)
        # yet fails scientific review and requires manual review
        self.assertEqual(dims["structural_completeness_score"], 100)
        self.assertEqual(dims["scientific_review_status"], "UNSUPPORTED_CLAIM_FLAGGED")
        self.assertEqual(dims["reference_verification_status"], "REVIEW_REQUIRED")
        self.assertEqual(review_bio3["decision"], "MANUAL_REVIEW_REQUIRED")
        self.assertFalse(
            review_bio3["human_review"]["automated_checks_establish_scientific_correctness"]
        )

    # --- Explainable final decisions & non-hardcoded IDs ---
    def test_explainable_final_decisions(self):
        # APPROVED
        approved = _valid_task("DEC-APP")
        res_app = quality_review(approved)
        self.assertEqual(res_app["decision"], "APPROVED")
        self.assertIn(res_app["decision"], REVIEW_DECISIONS)
        self.assertIn("passed", res_app["decision_explanation"]["rationale"].lower())

        # REJECTED must identify exact critical defect
        rejected = copy.deepcopy(_valid_task("BIO-001"))
        rejected["expected"] = {"gc_count": 0, "length": 9, "gc_percent": 0.0}
        res_rej = quality_review(rejected)
        self.assertEqual(res_rej["decision"], "REJECTED")
        self.assertIn("Incorrect reference answer", res_rej["decision_explanation"]["critical_defects"])
        self.assertIn("Incorrect reference answer", res_rej["decision_explanation"]["rationale"])

        # Major defect that prevents reliable evaluation -> MANUAL_REVIEW_REQUIRED
        manual_task = _valid_task("DEC-MAN")
        manual_task["task"] = "Compute ATGCGCGTA."
        res_man = quality_review(manual_task)
        self.assertEqual(res_man["decision"], "MANUAL_REVIEW_REQUIRED")
        self.assertIn("Ambiguous task", res_man["decision_explanation"]["major_defects"])

        # Major defect where task can still be evaluated -> APPROVED_WITH_REVISIONS
        evaluable_major = _valid_task("DEC-REV-MAJ")
        evaluable_major["rubric"] = [
            {"criterion": "Valid criterion", "points": 2},
            {"criterion": "Invalid zero point criterion", "points": 0},
        ]
        res_rev_maj = quality_review(evaluable_major)
        self.assertEqual(res_rev_maj["decision"], "APPROVED_WITH_REVISIONS")
        self.assertIn("Weak scoring rubric", res_rev_maj["decision_explanation"]["major_defects"])
        self.assertIn("evaluable", res_rev_maj["decision_explanation"]["rationale"].lower())

    # --- Report generation & terminal formatting ---
    def test_report_generation_and_terminal_formatting(self):
        tasks = json.loads(DATA.read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as tmpdir:
            reports_dir = Path(tmpdir) / "reports"
            written = generate_all_reports(tasks, output_dir=reports_dir)
            self.assertEqual(len(written), len(tasks))
            for task, report_path in zip(tasks, written):
                self.assertTrue(report_path.exists())
                payload = json.loads(report_path.read_text(encoding="utf-8"))
                self.assertEqual(payload["task_id"], task["id"])
                self.assertIn("decision_explanation", payload)
                self.assertIn("quality_dimensions", payload)
                self.assertFalse(
                    payload["human_review"][
                        "automated_checks_establish_scientific_correctness"
                    ]
                )

            single = generate_task_report(_valid_task("SINGLE-1"), output_dir=reports_dir)
            self.assertTrue(single.exists())

        output = format_task_output(_valid_task())
        self.assertNotIn("\\n", output)
        self.assertIn("\nFINAL DECISION:", output)

    # --- Regression tests for decision calibration ---
    def test_unsupported_conclusion_does_not_mean_false_reference(self):
        unsupported_task = _valid_task("REG-UNSUPPORTED")
        unsupported_task["scientific_validity_supported"] = False
        review = quality_review(unsupported_task)
        by_cat = {d["category"]: d for d in review["defects"]}

        self.assertIn("Scientific inaccuracy", by_cat)
        self.assertEqual(by_cat["Scientific inaccuracy"]["severity"], "Major")
        self.assertNotIn("Incorrect reference answer", by_cat)
        self.assertEqual(review["decision"], "MANUAL_REVIEW_REQUIRED")

    def test_demonstrably_false_reference_is_critical_and_rejected(self):
        false_task = _valid_task("REG-FALSE")
        false_task["expected"] = {"gc_count": 2, "length": 9, "gc_percent": 22.22}
        false_task["reference_answer"] = "22.22%"
        review = quality_review(false_task)
        by_cat = {d["category"]: d for d in review["defects"]}

        self.assertEqual(by_cat["Incorrect reference answer"]["severity"], "Critical")
        self.assertEqual(review["decision"], "REJECTED")

        flagged_false = _valid_task("REG-FLAGGED-FALSE")
        flagged_false["demonstrably_false_reference"] = True
        review_flagged = quality_review(flagged_false)
        self.assertEqual(review_flagged["decision"], "REJECTED")

    def test_missing_context_blocks_reliable_evaluation(self):
        missing_ctx = _valid_task("REG-CONTEXT")
        missing_ctx["task"] = "Is ATGCGCGTA pathogenic or healthy?"
        missing_ctx["expected"] = {"issue": "underspecified"}
        review = quality_review(missing_ctx)
        by_cat = {d["category"]: d for d in review["defects"]}

        self.assertEqual(by_cat["Missing context"]["severity"], "Major")
        self.assertEqual(review["decision"], "MANUAL_REVIEW_REQUIRED")

    def test_bio_003_receives_manual_review_required(self):
        tasks = json.loads(DATA.read_text(encoding="utf-8"))
        bio_003 = next(t for t in tasks if t["id"] == "BIO-003")
        review = quality_review(bio_003)
        by_cat = {d["category"]: d for d in review["defects"]}

        self.assertEqual(review["decision"], "MANUAL_REVIEW_REQUIRED")
        self.assertEqual(by_cat["Scientific inaccuracy"]["severity"], "Major")
        self.assertEqual(by_cat["Missing context"]["severity"], "Major")
        self.assertEqual(by_cat["Weak scoring rubric"]["severity"], "Minor")
        self.assertEqual(len(review["defects"]), len(by_cat))


if __name__ == "__main__":
    unittest.main()
