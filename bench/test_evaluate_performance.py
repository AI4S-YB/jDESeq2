#!/usr/bin/env python3
"""bench/evaluate_performance.py: the judgement is fail-closed and follows the reports."""
import importlib.util
import json
from pathlib import Path
import unittest

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("evaluate_performance", HERE / "evaluate_performance.py")
evaluate_performance = importlib.util.module_from_spec(spec)
spec.loader.exec_module(evaluate_performance)
THRESHOLDS = json.loads((HERE.parent / "verify/config/performance-thresholds.json").read_bytes())
SHA = "0" * 64


def pair(phase, index, java=2.0, r=4.0):
    return {"pair_id": f"{phase}-{index:03d}", "phase": phase, "admitted": phase == "measured",
            "byte_check": {"passed": True},
            "runs": {side: {"process_ok": True, "command": ["java", "-Xmx4096m", "-XX:+UseSerialGC"],
                            "metrics": {"elapsed_seconds": seconds, "peak_rss_kib": 100 * seconds}}
                     for side, seconds in (("R", r), ("Java", java))}}


def statistics(java=2.0, r=4.0):
    ratios = {"median": java / r, "p95": java / r, "median_ci95": [java / r, java / r], "p95_ci95": [java / r, java / r]}
    return {"pairs": 20, "ci": {"level": 0.95}, "outliers": "reported",
            "elapsed_seconds": {"R": {"median": r, "p95": r, "tukey_outlier_pairs": []},
                                "Java": {"median": java, "p95": java, "tukey_outlier_pairs": []}, "Java_over_R": dict(ratios)},
            "peak_rss_kib": {"R": {"median": 100 * r, "p95": 100 * r, "tukey_outlier_pairs": []},
                             "Java": {"median": 100 * java, "p95": 100 * java, "tukey_outlier_pairs": []},
                             "Java_over_R": dict(ratios)}}


def report(java=2.0, r=4.0):
    return {"status": "passed", "validation_only": False, "strict_binding": {"jar_sha256": SHA},
            "workload": {"profile": "main"}, "requested": {"warmup_pairs": 5, "measured_pairs": 20},
            "pairs": [pair("warmup", i, java, r) for i in range(5)] + [pair("measured", i, java, r) for i in range(20)],
            "statistics": statistics(java, r),
            "environment": {"affinity": [8], "numerical_threads": 1, "rlimit_as_bytes": 8 * 1024**3,
                            "jvm_options": ["-Xmx4096m"],
                            "host_load": {"start": {"loadavg": "1 2 3"}, "end": {"loadavg": "1 2 3"}}}}


def resident(java=2.0, r=4.0):
    """A complete report of bench/run_warm_core.py: one resident process per side, stage durations."""
    stage = lambda value: {"median": value, "p95": value, "tukey_outlier_pairs": [],
                           "median_ci95": [value, value], "p95_ci95": [value, value]}
    pair = lambda phase: {"phase": phase, "byte_check": {"passed": True},
                          "runs": {"R": {"fit": r, "write": 1.0}, "Java": {"fit": java, "write": 1.0}}}
    return {"status": "passed", "strict_binding": {"jar_sha256": SHA}, "cpu": 8, "rlimit_as": 8 * 1024**3,
            "environment": {name: "1" for name in evaluate_performance.THREAD_VARIABLES},
            "commands": {"Java": ["java", "-Xmx4096m", "-XX:+UseSerialGC"]}, "exits": {"R": 0, "Java": 0},
            "host_load": {"start": {"loadavg": "1 2 3"}, "end": {"loadavg": "1 2 3"}},
            "pairs": [pair("warmup") for _ in range(5)] + [pair("measured") for _ in range(20)],
            "statistics": {"ci": {"level": 0.95}, "outliers": "reported",
                           **{name: {"R": stage(r), "Java": stage(java), "Java_over_R": stage(java / r)}
                              for name in ("fit", "write", "fit_plus_write")}}}


def profile():
    return {"memory_bytes": {"max_rss_bytes": 1, "heap_used_max_bytes": 1, "heap_committed_max_bytes": 1,
                             "metaspace_used_max_bytes": 1, "native_estimate_bytes": 1},
            "gc_ms": {"total": 1.0}, "tlab_capacity_plus_outside_bytes_by_trigger_frame_not_exact_allocations": {"f": 1}}


def evidence(**changes):
    reports = {name: report(**changes.get(name, {})) for name in THRESHOLDS["scenarios"]}
    reports["original"] = {**reports["original"], "workload": {"profile": "original"}}
    return reports, {name: resident() for name in THRESHOLDS["warm_core_scenarios"]}, profile()


class EvaluateTests(unittest.TestCase):
    def judge(self, **changes):
        reports, warm_reports, jfr = evidence(**changes)
        return evaluate_performance.evaluate(THRESHOLDS, SHA, reports, warm_reports, jfr)

    def test_every_criterion_passes_on_complete_evidence(self):
        result = self.judge()
        self.assertTrue(result["passed"], result["detail"])
        self.assertEqual(len(result["criteria"]), 6)
        self.assertEqual(sorted(result["scenarios"]), sorted(THRESHOLDS["scenarios"]))
        self.assertAlmostEqual(result["detail"]["geometric_mean"]["value"], 0.5)

    def test_a_slow_scenario_fails_on_its_own_and_is_not_averaged_away(self):
        result = self.judge(apple107={"java": 6.0, "r": 4.0})
        self.assertFalse(result["passed"])
        self.assertFalse(result["detail"]["end_to_end_ratio"]["passed"])
        self.assertFalse(result["detail"]["end_to_end_ratio"]["per_scenario"]["apple107"])
        self.assertTrue(result["detail"]["end_to_end_ratio"]["per_scenario"]["mid_scale"])
        self.assertFalse(result["detail"]["geometric_mean"]["passed"])

    def test_missing_short_or_unbound_reports_cannot_pass(self):
        for name in THRESHOLDS["scenarios"]:
            reports, warm_reports, jfr = evidence()
            del reports[name]
            result = evaluate_performance.evaluate(THRESHOLDS, SHA, reports, warm_reports, jfr)
            self.assertFalse(result["passed"])
            self.assertEqual(result["detail"]["correctness_first"]["missing_reports"], [name])
        reports, warm_reports, jfr = evidence()
        reports["mid_scale"]["validation_only"] = True
        reports["litchi_real"]["pairs"][3]["byte_check"]["passed"] = False
        reports["original"]["strict_binding"]["jar_sha256"] = "f" * 64
        reports["rep7x7"]["pairs"][7]["admitted"] = False
        result = evaluate_performance.evaluate(THRESHOLDS, SHA, reports, warm_reports, jfr)
        unusable = result["detail"]["correctness_first"]["unusable_reports"]
        self.assertEqual(sorted(unusable), ["litchi_real", "mid_scale", "original", "rep7x7"])
        self.assertFalse(result["passed"])

    def test_memory_reporting_and_samples_are_part_of_the_judgement(self):
        reports, warm_reports, jfr = evidence()
        del reports["high_count"]["environment"]["host_load"]
        reports["sparse_peaks"]["requested"]["measured_pairs"] = 10
        del warm_reports["litchi_real"]
        result = evaluate_performance.evaluate(THRESHOLDS, SHA, reports, warm_reports, jfr)
        self.assertFalse(result["detail"]["peak_rss_and_reporting"]["passed"])
        self.assertFalse(result["detail"]["samples_and_records"]["passed"])
        self.assertFalse(result["detail"]["single_core_cold_and_warm"]["passed"])
        reports, warm_reports, jfr = evidence()
        result = evaluate_performance.evaluate(THRESHOLDS, SHA, reports, warm_reports, None)
        self.assertFalse(result["detail"]["peak_rss_and_reporting"]["passed"])

    def test_two_cpus_or_a_threaded_run_fail_the_single_core_criterion(self):
        for change in ({"affinity": [8, 9]}, {"numerical_threads": 4}):
            reports, warm_reports, jfr = evidence()
            reports["mid_scale"]["environment"].update(change)
            result = evaluate_performance.evaluate(THRESHOLDS, SHA, reports, warm_reports, jfr)
            self.assertFalse(result["detail"]["single_core_cold_and_warm"]["passed"])

    def test_original_workflow_report_is_read_from_its_controls(self):
        reports, warm_reports, jfr = evidence()
        original = reports["original"]
        env = original.pop("environment")
        original["controls"] = {"cpu": 8, "rlimit_as": env["rlimit_as_bytes"],
                                "environment": {name: "1" for name in evaluate_performance.THREAD_VARIABLES},
                                "host_load": env["host_load"]}
        result = evaluate_performance.evaluate(THRESHOLDS, SHA, reports, warm_reports, jfr)
        self.assertTrue(result["passed"], result["detail"])
        self.assertEqual(result["detail"]["peak_rss_and_reporting"]["per_scenario"]["original"]["jvm_options"],
                         ["-Xmx4096m", "-XX:+UseSerialGC"])
        original["controls"]["environment"]["OMP_NUM_THREADS"] = "4"
        result = evaluate_performance.evaluate(THRESHOLDS, SHA, reports, warm_reports, jfr)
        self.assertFalse(result["detail"]["single_core_cold_and_warm"]["passed"])

    def test_a_resident_report_is_judged_like_a_cold_one(self):
        cases = [("host load", lambda w: w.pop("host_load"), "peak_rss_and_reporting"),
                 ("jvm options", lambda w: w.update(commands={"Java": ["java"]}), "peak_rss_and_reporting"),
                 ("outlier list", lambda w: w["statistics"]["fit"]["R"].pop("tukey_outlier_pairs"),
                  "peak_rss_and_reporting"),
                 ("threads", lambda w: w["environment"].update(OMP_NUM_THREADS="4"), "single_core_cold_and_warm"),
                 ("short run", lambda w: w.update(pairs=w["pairs"][:15]), "samples_and_records"),
                 ("crashed worker", lambda w: w["exits"].update(Java=1), "correctness_first"),
                 ("another jar", lambda w: w["strict_binding"].update(jar_sha256="f" * 64), "correctness_first"),
                 ("unequal bytes", lambda w: w["pairs"][6]["byte_check"].update(passed=False), "correctness_first")]
        for label, change, criterion in cases:
            with self.subTest(label):
                reports, warm_reports, jfr = evidence()
                change(warm_reports["mid_scale"])
                result = evaluate_performance.evaluate(THRESHOLDS, SHA, reports, warm_reports, jfr)
                self.assertFalse(result["passed"], result["detail"][criterion])
                self.assertFalse(result["detail"][criterion]["passed"])
        # Warm reports handed over inside the cold dictionary are ignored there and judged once.
        reports, warm_reports, jfr = evidence()
        reports["warm-mid_scale"] = warm_reports["mid_scale"]
        result = evaluate_performance.evaluate(THRESHOLDS, SHA, reports, warm_reports, jfr)
        self.assertTrue(result["passed"], result["detail"])
        self.assertEqual(sorted(result["scenarios"]), sorted(THRESHOLDS["scenarios"]))


if __name__ == "__main__":
    unittest.main()
