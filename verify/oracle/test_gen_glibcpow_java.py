#!/usr/bin/env python3
"""Regeneration gates using explicitly supplied, pinned glibc 2.35 data."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

GENERATOR = Path(__file__).resolve().with_name('gen_glibcpow_java.py')
spec = importlib.util.spec_from_file_location('gen_glibcpow_java', GENERATOR)
gen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class GeneratorTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix='deseq2-pow-regen-')
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.src = self.root / 'C sources'
        self.src.mkdir()
        for name in gen.SOURCE_HASHES:
            shutil.copyfile(self.source / name, self.src / name)
        self.out = self.root / 'GlibcPow.java'
        self.manifest = self.root / 'manifest.json'
        self.original = self.template.read_bytes()

    def invoke(self, *args):
        # Never execute Python from inside the directory holding upstream C.
        return subprocess.run([sys.executable, '-IB', '-X', 'utf8', str(GENERATOR), *map(str, args)],
                              cwd=self.root, capture_output=True, encoding='utf-8', timeout=30)

    def generate(self, *, template=None, out=None, manifest=None):
        return self.invoke('--source-dir', self.src, '--template', template or self.template,
                           '--output', out or self.out, '--manifest', manifest or self.manifest)

    def rejected(self, result, reason):
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn(reason, result.stderr)
        self.assertFalse(self.out.exists())
        self.assertFalse(self.manifest.exists())

    def test_two_independent_runs_equal_the_template(self):
        second = self.root / 'separate output'
        second.mkdir()
        for result in (self.generate(), self.generate(out=second / self.out.name,
                                                     manifest=second / self.manifest.name)):
            self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.out.read_bytes(), self.original)
        self.assertEqual((second / self.out.name).read_bytes(), self.original)
        self.assertEqual(self.manifest.read_bytes(), (second / self.manifest.name).read_bytes())
        record = json.loads(self.manifest.read_bytes())
        self.assertEqual(record['source_package'], '2.35-0ubuntu3.20')
        self.assertEqual(record['source'], {name: digest(self.src / name) for name in gen.SOURCE_HASHES})
        self.assertEqual(record['counts'], {'log_table': 128, 'exp_interleaved': 256,
                                            'log_poly': 7, 'exp_poly': 4})
        self.assertEqual(record['generator'], digest(GENERATOR))
        self.assertEqual(record['template'], digest(self.template))
        self.assertEqual(record['output'], digest(self.out))

    def test_regenerates_numbers_and_preserves_algorithm_text(self):
        text = self.original.decode('utf-8')
        changed = text.replace('0x3fe62e42fefa3800L', '0x0000000000000000L', 1)
        changed = changed.replace('EXP_SBITS[1] = 0x3ff0000000000000L;',
                                  'EXP_SBITS[1] = 0x0000000000000000L;', 1)
        self.assertNotEqual(changed, text)
        annotation = '        // Regeneration must preserve this comment.\n'
        changed = changed.replace(gen.FINAL_FMA, annotation + gen.FINAL_FMA, 1)
        template = self.root / 'drift.java'
        template.write_bytes(changed.encode('utf-8'))
        result = self.generate(template=template)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.out.read_text(encoding='utf-8'), text.replace(gen.FINAL_FMA, annotation + gen.FINAL_FMA, 1))
        self.assertEqual(template.read_bytes(), changed.encode('utf-8'))

    def test_missing_arguments(self):
        self.rejected(self.invoke('--source-dir', self.src), 'required')

    def test_missing_source(self):
        (self.src / gen.EXP_NAME).unlink()
        self.rejected(self.generate(), 'missing regular source')

    def test_changed_pinned_source(self):
        path = self.src / gen.LOG_NAME
        data = bytearray(path.read_bytes())
        data[-1] ^= 1
        path.write_bytes(data)
        self.rejected(self.generate(), f'unexpected {gen.LOG_NAME} SHA-256')

    def test_wrong_upstream_table_count(self):
        log, exp = ((self.src / name).read_text(encoding='utf-8') for name in (gen.LOG_NAME, gen.EXP_NAME))
        # Exercise structural validation independently of the earlier SHA gate.
        damaged_log, n = re.subn(r'(?m)^A\([^\n]+\)\n', '', log, count=1)
        self.assertEqual(n, 1)
        with self.assertRaisesRegex(ValueError, 'log table: expected 128 rows, got 127'):
            gen.parse_data(damaged_log, exp)
        damaged_exp, n = re.subn(r'(?m)^0x0, 0x3ff0000000000000,\n', '', exp, count=1)
        self.assertEqual(n, 1)
        with self.assertRaisesRegex(ValueError, 'exp table pairs: expected 128 rows, got 127'):
            gen.parse_data(log, damaged_exp)

    def test_existing_output_kept(self):
        self.out.write_bytes(b'original output')
        result = self.generate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('output already exists', result.stderr)
        self.assertEqual(self.out.read_bytes(), b'original output')
        self.assertFalse(self.manifest.exists())

    def test_existing_manifest_leaves_no_java_output(self):
        self.manifest.write_bytes(b'original manifest')
        result = self.generate()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('output already exists', result.stderr)
        self.assertFalse(self.out.exists())
        self.assertEqual(self.manifest.read_bytes(), b'original manifest')

    def test_output_and_manifest_cannot_alias(self):
        self.rejected(self.generate(manifest=self.out), 'must be distinct')

    def test_second_exclusive_open_failure_rolls_back_new_output(self):
        self.manifest.write_bytes(b'keep this file')
        with self.assertRaises(FileExistsError):
            gen.write_new([(self.out, b'new Java'), (self.manifest, b'new manifest')])
        self.assertFalse(self.out.exists())
        self.assertEqual(self.manifest.read_bytes(), b'keep this file')

    def test_rejects_duplicate_constant_even_if_not_a_bit_literal(self):
        template = self.root / 'duplicate.java'
        template.write_bytes(self.original.replace(b'    private static final double LN2HI = ',
                             b'    private static final double LN2HI = 0.0;\n    private static final double LN2HI = ', 1))
        self.rejected(self.generate(template=template), 'LN2HI: expected one match, got 2')

    def test_rejects_old_algorithm(self):
        template = self.root / 'old-algorithm.java'
        template.write_bytes(self.original.replace(gen.FINAL_FMA.encode(),
                            b'        double p = ar3 * poly;\n        double lo = lo1 + lo2 + lo3 + lo4 + p;', 1))
        self.rejected(self.generate(template=template), 'stale GlibcPow algorithm')

    def test_rejects_wrong_template_table_layout(self):
        template = self.root / 'bad-index.java'
        template.write_bytes(self.original.replace(b'EXP_SBITS[1] = ', b'EXP_SBITS[0] = ', 1))
        self.rejected(self.generate(template=template), 'unexpected exp-table template row 0')

    def test_does_not_erase_static_logic(self):
        template = self.root / 'static-logic.java'
        template.write_bytes(self.original.replace(b'    static {\n', b'    static {\n        checkTables();\n', 1))
        self.rejected(self.generate(template=template), 'static table block: expected 256 rows')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir', type=Path, required=True)
    parser.add_argument('--template', type=Path, required=True)
    args = parser.parse_args()
    GeneratorTests.source = args.source_dir.resolve()
    GeneratorTests.template = args.template.resolve()
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(GeneratorTests)
    return not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful()


if __name__ == '__main__':
    raise SystemExit(main())
