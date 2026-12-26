#!/usr/bin/env python3
"""Offline negative controls for the full-workflow benchmark (no timing or R)."""
import importlib.util
from pathlib import Path
import tempfile
import unittest

spec = importlib.util.spec_from_file_location('original_bench', Path(__file__).with_name('run_original_benchmark.py'))
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)


class OriginalBenchmarkTest(unittest.TestCase):
    def test_every_pdf_and_both_tables_per_pair_are_required(self):
        self.assertEqual(len(bench.EXPECTED), 12)
        self.assertEqual(4, sum(name.endswith('_MAplot.pdf') for name in bench.EXPECTED))
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out/'tmp').mkdir()
            for name in (bench.RUN_FILES - {'tmp'}) | bench.EXPECTED:
                (out/name).write_bytes(name.encode())
            hashes = {n: bench.fair.sha256(out/n) for n in bench.EXPECTED}
            self.assertEqual(len(bench.check_outputs(out, hashes)), 12)
            pdf = out/'J15_vs_J21_MAplot.pdf'
            pdf.write_bytes(b'another PDF')
            with self.assertRaisesRegex(bench.fair.GateError, 'byte mismatch'):
                bench.check_outputs(out, hashes)
            pdf.unlink()
            with self.assertRaisesRegex(bench.fair.GateError, 'inventory'):
                bench.check_outputs(out, hashes)

    def test_pass_boolean_alone_is_not_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            (directory/'workflow.json').write_bytes(b'{"passed":true}')
            with self.assertRaises((KeyError, bench.fair.GateError)):
                bench.validate_workflow(directory, directory/'pure.jar', directory)


if __name__ == '__main__':
    unittest.main()
