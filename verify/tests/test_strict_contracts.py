#!/usr/bin/env python3
"""Negative controls for the numeric/byte and archive gates (stdlib only)."""
import hashlib
import importlib.util
import json
import pathlib
import struct
import subprocess
import sys
import tempfile
import unittest
import zipfile

ROOT = pathlib.Path(__file__).resolve().parents[2]

def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

cmp = load('strict_compare', ROOT/'verify/compare_strict.py')
artifact = load('artifact', ROOT/'verify/tests/check_artifact.py')


class TableContractTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.r = pathlib.Path(self.tmp.name)/'r.csv'
        self.j = pathlib.Path(self.tmp.name)/'j.csv'

    def result(self, r, j):
        self.r.write_bytes(r); self.j.write_bytes(j)
        return cmp.compare_file(self.r, self.j)

    def test_one_bit_difference(self):
        adjacent = struct.unpack('>d', bytes.fromhex('3ff0000000000001'))[0]
        r = self.result(b'gene,value\ng,1\n', ('gene,value\ng,%.17g\n' % adjacent).encode())
        self.assertEqual(r['columns']['value']['different'], 1)

    def test_signed_zero_and_missing_boolean(self):
        r = self.result(b'gene,value,dispOutlier\ng,0,\n', b'gene,value,dispOutlier\ng,-0,FALSE\n')
        self.assertEqual(r['columns']['value']['different'], 1)
        self.assertEqual(r['columns']['dispOutlier']['different'], 1)

    def test_missing_categories_not_collapsed(self):
        r = self.result(b'gene,value\ng,NA\n', b'gene,value\ng,NaN\n')
        self.assertEqual(r['columns']['value']['different'], 1)

    def test_bytes_are_not_normalized(self):
        r = self.result(b'gene,value\ng,1\n', b'"gene","value"\r\n"g", 1\r\n')
        self.assertEqual(r['columns']['value']['different'], 0)
        self.assertFalse(r['bytes_equal'])

    def test_absent_empty_ragged_and_reordered_fail(self):
        self.r.write_bytes(b'gene,value\ng,1\n')
        with self.assertRaises(ValueError): cmp.compare_file(self.r, self.j)
        for j in (b'', b'gene,value\n', b'gene,value\ng\n', b'gene,value\ng,1\ng,1\n'):
            with self.assertRaises(ValueError): self.result(b'gene,value\ng,1\n', j)
        with self.assertRaises(ValueError):
            self.result(b'gene,value\na,1\nb,2\n', b'gene,value\nb,2\na,1\n')

    def test_empty_manifest_exit_is_failure(self):
        root = pathlib.Path(self.tmp.name)
        (root/'verify/corpus').mkdir(parents=True)
        cmd = [sys.executable, '-I', str(ROOT/'verify/compare_strict.py'),
               '--root', str(root), '--java-root', str(root/'out')]
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn(b'STRICT FAIL', p.stdout)


class FrozenCorpusTest(unittest.TestCase):
    def test_inventory_requires_every_reference_and_metadata_file(self):
        lock, inputs, refs = cmp.frozen_files(ROOT)
        self.assertEqual(37, len(inputs))
        self.assertEqual(306, len(refs))
        for missing in ('verify/corpus/apple_factorial/annotation.csv', min(refs)):
            with self.subTest(missing=missing), tempfile.TemporaryDirectory() as tmp:
                root = pathlib.Path(tmp)
                path = root/'verify/config/strict-corpus-lock.json'
                path.parent.mkdir(parents=True)
                path.write_text(json.dumps(dict(lock, files={k: v for k, v in lock['files'].items()
                                                           if k != missing})), encoding='utf-8')
                with self.assertRaisesRegex(ValueError, 'inventory'):
                    cmp.frozen_files(root)

    def test_identical_file_bytes_do_not_hide_unexpected_or_renamed_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            actual = root / 'java'
            for case in cmp.CASES:
                ref = root / 'verify/corpus' / case / 'ref'
                ref.mkdir(parents=True)
                (ref.parent / 'counts.csv').write_bytes(b'counts')
                (actual / case).mkdir(parents=True)
                for name in cmp.expected_files(case):
                    for target in (ref / name, actual / case / name):
                        target.write_bytes(b'gene,value\ng,1\n')
            command = [sys.executable, '-IB', str(ROOT / 'verify/compare_strict.py'),
                       '--root', str(root), '--java-root', str(actual)]
            self.assertEqual(0, subprocess.run(command, capture_output=True).returncode)
            old = actual / 'apple_factorial' / 'lrt_stage.csv'
            extra = old.with_name('factorial_lrt_stage.csv')
            extra.write_bytes(old.read_bytes())
            for remove_expected in (False, True):
                if remove_expected:
                    old.unlink()
                result = subprocess.run(command, capture_output=True)
                self.assertNotEqual(0, result.returncode)
                self.assertIn(b'Java inventory', result.stdout)

    def test_hash_gate_rejects_one_changed_byte_before_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            source = root/'input.csv'
            source.write_bytes(b'id,n\ng,1\n')
            hashes = {'input.csv': hashlib.sha256(source.read_bytes()).hexdigest()}
            cmp.verify_hashes(root, hashes)
            source.write_bytes(b'id,n\ng,0\n')
            with self.assertRaisesRegex(ValueError, 'Frozen hash mismatch: input.csv'):
                cmp.verify_hashes(root, hashes)
            source.unlink()
            with self.assertRaisesRegex(ValueError, 'Missing regular input/reference'):
                cmp.verify_hashes(root, hashes)


class ArtifactContractTest(unittest.TestCase):
    def test_real_cli_rejects_payload_missing_and_duplicate(self):
        with tempfile.TemporaryDirectory() as tmp:
            jar = pathlib.Path(tmp)/'example.jar'
            for extra, missing, expected in ((None, False, 0), ('native/foo.so',False,1),
                                             ('native/foo.dll',False,1), ('org/deseq2/DebugProbe.class',False,1),
                                             ('dev/ludovic/netlib/blas/InstanceBuilder.class',False,1),
                                             ('org/netlib/lapack/NativeLAPACK.class',False,1),
                                             ('org/deseq2/util/PlatformNativeLoader$Platform.class',False,1),
                                             (None,True,1)):
                with zipfile.ZipFile(jar, 'w') as z:
                    for name in artifact.REQUIRED:
                        if missing and name.endswith('.bin'): continue
                        z.writestr(name, b'fixture')
                    if extra: z.writestr(extra,b'forbidden')
                result = subprocess.run([sys.executable,'-I',str(ROOT/'verify/tests/check_artifact.py'),str(jar)],
                                        stdout=subprocess.PIPE,stderr=subprocess.PIPE)
                self.assertEqual(result.returncode, expected, result.stderr.decode())


if __name__ == '__main__':
    unittest.main()
