#!/usr/bin/env python3
"""Linux tool tests; no Java build, R install, network, or corpus writes.
Run: python3 -I -B bench/test_fair_benchmark.py
All fixtures and subprocess artifacts live under /tmp/fair-bench.tests.*.
"""
import contextlib
import importlib.util
import io
import json
import os
from pathlib import Path
import shutil
import signal
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location("fair_benchmark", Path(__file__).with_name("run_fair_benchmark.py"))
fair = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fair)


@unittest.skipUnless(sys.platform.startswith("linux"), "requires Linux GNU time/taskset/prlimit")
class RunnerTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="fair-bench.tests.", dir="/tmp")
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.reference = self.base / "reference"
        self.reference.mkdir()
        for name in fair.EXPECTED:
            (self.reference / name).write_bytes(b"gene,value\ng1,1.0\n")
        self.tools = {k: fair.linux_tool(v) for k, v in
                      (("time", "/usr/bin/time"), ("taskset", "taskset"), ("prlimit", "prlimit"))}
        self.cpu = min(os.sched_getaffinity(0))
        self.settings = dict(env=fair.controlled_env(self.base), cpu=self.cpu,
                             memory_bytes=1024**3, tools=self.tools, timeout=20)

    def command(self, mode="ok"):
        code = ("import os,pathlib,shutil,signal,sys; "
                "out=pathlib.Path(sys.argv[1]); out.mkdir(); "
                f"names={list(fair.EXPECTED)!r}; "
                "[(out/n).write_bytes(b'gene,value\\ng1,1.0\\n') for n in names]; ")
        if mode == "different":
            # Numerically equivalent formatting MUST still fail raw bytes.
            code += "(out/names[0]).write_bytes(b'gene,value\\ng1,1.00\\n'); "
        elif mode == "missing":
            code += "(out/names[0]).unlink(); "
        elif mode == "extra":
            code += "(out/'extra.csv').write_text('not allowed'); "
        elif mode == "exit":
            code += "print('intentional failure',file=sys.stderr); sys.exit(23); "
        elif mode == "signal":
            code += "os.kill(os.getpid(),signal.SIGTERM); "
        return [sys.executable, "-I", "-c", code]

    def pair(self, r_mode="ok", j_mode="ok", phase="measured", index=1):
        return fair.execute_pair(phase, index, self.base,
                                 {"R": self.command(r_mode), "Java": self.command(j_mode)},
                                 self.reference, {}, self.settings)

    def test_success_fresh_outputs_logs_metrics_and_alternating_order(self):
        a, b = self.pair(index=1), self.pair(index=2)
        self.assertTrue(a["admitted"] and b["admitted"])
        self.assertEqual(a["order"], ["R", "Java"])
        self.assertEqual(b["order"], ["Java", "R"])
        for pair in (a, b):
            for side, record in pair["runs"].items():
                self.assertEqual(record["returncode"], 0)
                self.assertEqual(record["time_returncode"], 0)
                self.assertGreater(record["metrics"]["peak_rss_kib"], 0)
                self.assertIn("stderr.log", record["logs"])
                self.assertEqual(len(pair["byte_check"]["files"][side]), 12)
                self.assertIn("--cpu-list", record["timed_command"])
                self.assertIn("--as=1073741824:1073741824", record["timed_command"])
                self.assertTrue(Path(record["cwd"], "run.json").is_file())
        self.assertNotEqual(a["runs"]["R"]["cwd"], b["runs"]["R"]["cwd"])

    def test_subprocess_failure_keeps_real_exit_and_stderr_and_cannot_enter_stats(self):
        pair = self.pair(r_mode="exit")
        self.assertIn("error", pair)
        self.assertEqual(pair["runs"]["R"]["returncode"], 23)
        self.assertEqual(pair["runs"]["R"]["time_returncode"], 23)
        self.assertIn("intentional failure", Path(pair["runs"]["R"]["cwd"], "stderr.log").read_text())
        self.assertEqual(len(pair["runs"]["R"]["output_files"]), 12)
        self.assertNotIn("Java", pair["runs"])
        with self.assertRaises(fair.GateError):
            fair.summarize([pair], bootstrap=20)

    def test_signal_is_not_misreported_as_exit_zero(self):
        pair = self.pair(r_mode="signal")
        self.assertIn("error", pair)
        record = pair["runs"]["R"]
        self.assertEqual(record["returncode"], -signal.SIGTERM)
        self.assertEqual(record["time_returncode"], 128 + signal.SIGTERM)
        self.assertFalse(record["process_ok"])

    def test_timeout_rejected_and_artifacts_retained(self):
        command = [sys.executable, "-I", "-c", "import time; time.sleep(30)"]
        settings = dict(self.settings, timeout=0.05)
        record = fair.run_process(command, self.base / "timeout", "test/timeout", **settings)
        self.assertTrue(record["timed_out"])
        self.assertFalse(record["process_ok"])
        self.assertIsNone(record["returncode"])
        self.assertTrue((self.base / "timeout/run.json").is_file())

    def test_byte_difference_is_rejected(self):
        pair = self.pair(j_mode="different")
        self.assertFalse(pair["admitted"])
        self.assertIn("raw byte mismatch", pair["error"])
        with self.assertRaises(fair.GateError):
            fair.summarize([pair], bootstrap=20)

    def test_identical_but_wrong_sides_are_rejected_against_bound_reference(self):
        pair = self.pair(r_mode="different", j_mode="different")
        self.assertIn("R/strict-reference raw byte mismatch", pair["error"])
        self.assertFalse(pair["admitted"])

    def test_missing_output_is_rejected(self):
        pair = self.pair(j_mode="missing")
        self.assertIn("output set mismatch: missing=", pair["error"])
        self.assertFalse(pair["admitted"])
        with self.assertRaises(fair.GateError):
            fair.summarize([pair], bootstrap=20)

    def test_extra_output_is_rejected(self):
        self.assertIn("extra.csv", self.pair(j_mode="extra")["error"])

    def test_warmup_is_checked_but_excluded(self):
        pair = self.pair(phase="warmup")
        self.assertTrue(pair["byte_check"]["passed"])
        self.assertFalse(pair["admitted"])
        with self.assertRaises(fair.GateError):
            fair.summarize([pair], bootstrap=20)

    def test_changed_staged_input_rejected_before_process_launch(self):
        path = self.base / "counts.csv"
        path.write_bytes(b"original")
        inventory = {str(path): fair.sha256(path)}
        path.write_bytes(b"changed")
        with patch.object(fair, "run_process", side_effect=AssertionError("must not launch")):
            pair = fair.execute_pair("measured", 1, self.base, {}, self.reference, inventory, self.settings)
        self.assertIn("changed", pair["error"])
        self.assertFalse(pair["runs"])

    def test_affinity_and_memory_and_thread_environment_are_enforced(self):
        code = ("import json,os,resource; print(json.dumps([sorted(os.sched_getaffinity(0)),"
                "resource.getrlimit(resource.RLIMIT_AS), os.environ['OMP_NUM_THREADS']]))")
        record = fair.run_process([sys.executable, "-I", "-c", code], self.base / "controls", "controls", **self.settings)
        self.assertTrue(record["process_ok"])
        self.assertEqual(json.loads((self.base / "controls/stdout.log").read_text()),
                         [[self.cpu], [1024**3, 1024**3], "1"])

    def test_median_p95_and_bootstrap_ratio(self):
        pairs = [{"admitted": True, "phase": "measured", "byte_check": {"passed": True},
                  "runs": {side: {"process_ok": True, "metrics": {"elapsed_seconds": value * factor,
                            "peak_rss_kib": 100 * value * factor}}
                           for side, factor in (("R", 1), ("Java", 2))}}
                 for value in (1, 2, 3, 4, 5)]
        report = fair.summarize(pairs, bootstrap=200)
        self.assertEqual(report["elapsed_seconds"]["R"]["median"], 3)
        self.assertAlmostEqual(report["elapsed_seconds"]["R"]["p95"], 4.8)
        self.assertEqual(report["elapsed_seconds"]["Java_over_R"]["median_ci95"], [2.0, 2.0])
        self.assertEqual(report, fair.summarize(pairs, bootstrap=200))

    def test_short_runs_need_explicit_validation_flag_and_defaults_are_5_20(self):
        args = ["--jar", "unused", "--strict-manifest", "unused", "--strict-summary", "unused"]
        parsed = fair.parser().parse_args(args)
        self.assertEqual((parsed.warmup, parsed.measured), (5, 20))
        with contextlib.redirect_stderr(io.StringIO()) as stderr:
            rc = fair.main([*args, "--warmup", "1", "--measured", "2"])
        self.assertEqual(rc, 1)
        self.assertIn("--validation-only", stderr.getvalue())

    def test_non_temporary_output_parent_rejected(self):
        with self.assertRaises(fair.GateError):
            fair.create_output(Path("/usr"))


class BindingTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="fair-bench.tests.binding.",
                                                dir="/tmp" if sys.platform.startswith("linux") else None)
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.root, self.archive = self.base / "repo", self.base / "strict-corpus"
        self.archive.mkdir()
        self.jar = self.base / "pure.jar"
        with zipfile.ZipFile(self.jar, "w") as jar:
            jar.writestr("META-INF/MANIFEST.MF", "Manifest-Version: 1.0\n")
        self.manifest_path, self.summary_path = self.archive / "manifest.json", self.archive / "strict.json"
        inputs, profiles, entries = {}, {}, {}
        for case in fair.CASES:
            source = self.root / "verify/corpus" / case
            (source / "ref").mkdir(parents=True)
            (self.archive / case).mkdir()
            (source / "counts.csv").write_bytes(b"counts\n")
            inputs[(source / "counts.csv").relative_to(self.root).as_posix()] = fair.sha256(source / "counts.csv")
            profiles[case] = "quoted" if case in ("apple85", "apple107", "apple128", "apple145") else "main"
            for name in fair.expected_for_case(case):
                ref = source / "ref" / name
                ref.write_bytes(b"gene,value\ng1,1\n")
                inputs[ref.relative_to(self.root).as_posix()] = digest = fair.sha256(ref)
                shutil.copyfile(ref, self.archive / case / name)
                entries[case + "/" + name] = {"bytes_equal": True, "reference_sha256": digest, "java_sha256": digest,
                    "columns": {"gene": {"different": 0, "n": 1, "same": 1}}}
            (self.archive / (case + ".run.log")).write_text(
                "[0s][info][class,load] org.deseq2.DESeqAnalysis source: " + self.jar.as_uri() + "\n")
        self.manifest = {"jar_sha256": fair.sha256(self.jar), "inputs": inputs, "profiles": profiles}
        self.summary = {"passed": True, "level": "bytes", "structural_errors": [], "numeric_differences": 0,
                        "byte_different_files": 0, "files_checked": 306, "files": entries}
        (self.archive / "status.tsv").write_text("\n".join(c + "\t0" for c in fair.CASES) + "\n")
        (self.archive / "java-version.log").write_text("test fixture JVM (not performance evidence)\n")
        self.save()

    def save(self):
        fair.write_json(self.manifest_path, self.manifest)
        fair.write_json(self.summary_path, self.summary)

    def validate(self):
        return fair.validate_binding(self.root, self.jar, self.manifest_path, self.summary_path)

    def test_full_binding_accepted(self):
        binding = self.validate()
        self.assertEqual(binding["csv_files"], 306)
        self.assertEqual(binding["cases"], 30)
        self.assertEqual(binding["jar_sha256"], fair.sha256(self.jar))

    def test_different_jar_rejected(self):
        with self.jar.open("ab") as stream:
            stream.write(b"different jar")
        with self.assertRaisesRegex(fair.GateError, "JAR SHA"):
            self.validate()

    def test_numeric_only_summary_rejected(self):
        self.summary["level"] = "numeric"
        self.save()
        with self.assertRaisesRegex(fair.GateError, "byte-level"):
            self.validate()

    def test_unbound_passed_summary_rejected(self):
        self.summary["files"][next(iter(self.summary["files"]))]["java_sha256"] = "0" * 64
        self.save()
        with self.assertRaisesRegex(fair.GateError, "hash binding"):
            self.validate()

    def test_missing_summary_file_rejected(self):
        self.summary["files"].pop(next(iter(self.summary["files"])))
        self.save()
        with self.assertRaisesRegex(fair.GateError, "file set"):
            self.validate()

    def test_changed_archived_output_rejected(self):
        (self.archive / "constant_expr" / fair.EXPECTED[0]).write_bytes(b"changed")
        with self.assertRaisesRegex(fair.GateError, "archived strict output"):
            self.validate()

    def test_generated_lambda_is_bound_through_its_audited_host_class(self):
        path = self.archive / "constant_expr.run.log"
        with path.open("a") as stream:
            stream.write("[0s][info][class,load] org.deseq2.DESeqAnalysis$$Lambda$1/0x123 source: org.deseq2.DESeqAnalysis\n")
        self.assertEqual(self.validate()["csv_files"], 306)

    def test_unbound_generated_lambda_rejected(self):
        path = self.archive / "constant_expr.run.log"
        with path.open("a") as stream:
            stream.write("[0s][info][class,load] org.deseq2.Other$$Lambda$1/0x123 source: org.deseq2.Other\n")
        with self.assertRaisesRegex(fair.GateError, "unbound backend"):
            self.validate()

    def test_backend_native_path_rejected(self):
        path = self.archive / "constant_expr.run.log"
        with path.open("a") as stream:
            stream.write("[0s][info][class,load] dev.ludovic.netlib.blas.JNIBLAS source: " + self.jar.as_uri() + "\n")
        with self.assertRaisesRegex(fair.GateError, "forbidden backend"):
            self.validate()

    def test_failed_admission_writes_report_and_never_starts_timed_process(self):
        self.summary["passed"] = False
        self.save()
        args = ["--root", str(self.root), "--jar", str(self.jar), "--strict-manifest", str(self.manifest_path),
                "--strict-summary", str(self.summary_path), "--output-parent", str(self.base)]
        with patch.object(fair, "run_process", side_effect=AssertionError("must not launch")), \
                contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            rc = fair.main(args)
        self.assertEqual(rc, 1)
        reports = list(self.base.glob("fair-bench.*/summary.json"))
        if not sys.platform.startswith("linux"):
            # The Linux-only runner rejects the platform before allocating
            # an output directory. validate_binding is still tested above.
            self.assertEqual(reports, [])
            return
        self.assertEqual(len(reports), 1)
        report = json.loads(reports[0].read_text())
        self.assertEqual(report["status"], "failed")
        self.assertIsNone(report["statistics"])
        self.assertEqual(report["pairs"], [])


if __name__ == "__main__":
    unittest.main(verbosity=2)
