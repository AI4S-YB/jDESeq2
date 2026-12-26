#!/usr/bin/env python3
"""Negative controls for the extension gate; fixtures require neither R nor a JVM."""
import importlib.util
from pathlib import Path
import struct
import tempfile
import unittest

PATH = Path(__file__).resolve().parents[1] / 'check_extended_features.py'
spec = importlib.util.spec_from_file_location('extended', PATH)
gate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gate)

GENES = ['基因1', 'g2', 'g3']
SAMPLES = [f's{i}' for i in range(12)]
COMP = 'J15_vs_J21'
SIGNAL = 0x7ff00000000007a2
QUIET = 0x7ff80000000007a2
PAYLOAD = struct.pack('>ddQQdd', -0.0, 0.5, SIGNAL, QUIET, 2.0, 1.0)


def frame(method, comparison, keys=GENES, payload=PAYLOAD):
    labels = [s.encode('utf-8') for s in [method, comparison, *keys]]
    return (b'ES01' + struct.pack('>I', len(keys)) +
            b''.join(struct.pack('>I', len(s)) + s for s in labels) + payload)


class ExtendedFeaturesTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root/'R').mkdir()
        self.ref = self.root/'R'/(COMP+'-normal')
        self.csv = self.root/'normal'/(COMP+'_shrink.csv')
        self.observed = self.root/'normal-observed'/self.csv.name
        self.bits = self.root/'normal-bits'/(COMP+'.bits')
        self.fixture('normal')

    def fixture(self, method):
        direct = self.root/method
        observed = self.root/(method+'-observed')
        bits = self.root/(method+'-bits')
        for directory in (direct, observed, bits):
            directory.mkdir()
        for comparison in gate.COMPARISONS:
            ref = self.root/'R'/f'{comparison}-{method}'
            ref.with_suffix('.rows').write_bytes(('\n'.join(GENES)+'\n').encode())
            ref.with_suffix('.cols').write_bytes(b'lfcShrink\nlfcSEShrink\n')
            ref.with_suffix('.bits').write_bytes(PAYLOAD)
            (bits/(comparison+'.bits')).write_bytes(frame(method, comparison))
            rows = ['gene,lfcShrink,lfcSEShrink', '基因1,-0,0.5', 'g2,NA,NA', 'g3,2,1']
            if method == 'normal':
                rows = [row + suffix for row, suffix in zip(rows, (',statShrink,pvalueShrink',
                                                                  ',0,1', ',NA,NA', ',2,0.05'))]
            for directory in (direct, observed):
                (directory/(comparison+'_shrink.csv')).write_bytes(('\n'.join(rows)+'\n').encode())
                for suffix in ('results', 'dispersions', 'size_factors'):
                    (directory/f'{comparison}_{suffix}.csv').write_bytes(b'same export\n')

    def check(self, method='normal'):
        return gate.check_feature(self.root, method, GENES, SAMPLES)

    def test_three_methods_require_both_channels_and_all_exports(self):
        self.fixture('apeglm')
        self.fixture('ashr')
        for method in ('normal', 'apeglm', 'ashr'):
            with self.subTest(method=method):
                result = self.check(method)
                self.assertTrue(result['passed'], result)
                self.assertEqual(24, result['values'])
                self.assertEqual(24, result['raw_bits']['values'])
                self.assertEqual(16, len(result['observer']['files']))
                self.assertEqual({'7ff00000000007a2': 1, '7ff80000000007a2': 1},
                                 result['raw_bits']['comparisons'][0]['reference_na'])
                (self.root/(method+'-bits')/(COMP+'.bits')).unlink()
                failed = self.check(method)
                self.assertTrue(failed['csv_passed'])
                self.assertFalse(failed['passed'])
                self.assertEqual(1, failed['raw_bits']['invalid'])

    def test_literal_na_required_for_both_r_payloads_and_not_for_finite(self):
        original = self.csv.read_bytes()
        for pair in (b'NaN,NA', b'NA,NaN', b',NA', b'NA,', b'na,NA', b' NA,NA', b'NA,0'):
            with self.subTest(pair=pair):
                changed = original.replace(b'g2,NA,NA', b'g2,'+pair)
                for path in (self.csv, self.observed):
                    path.write_bytes(changed)
                result = self.check()
                self.assertTrue(result['observer']['passed'])
                self.assertTrue(result['raw_bits']['passed'])
                self.assertFalse(result['passed'])
                self.assertEqual(1, result['different'])
        for replacement in (b'NA', b'NaN', b'0', b'-5e-324'):
            self.csv.write_bytes(original.replace(b',-0,', b','+replacement+b','))
            self.assertFalse(gate.compare(self.ref, self.csv, 'normal')['passed'])

    def test_non_na_nan_has_its_own_text_and_exact_raw_payload(self):
        payload = PAYLOAD[:16] + struct.pack('>Q', 0x7ff8000000000011) + PAYLOAD[24:]
        self.ref.with_suffix('.bits').write_bytes(payload)
        self.bits.write_bytes(frame('normal', COMP, payload=payload))
        result = self.check()
        self.assertFalse(result['csv_passed'])  # ordinary NaN cannot print as NA
        self.assertTrue(result['raw_bits']['passed'])
        for path in (self.csv, self.observed):
            path.write_bytes(path.read_bytes().replace(b'g2,NA,NA', b'g2,NaN,NA'))
        self.assertTrue(self.check()['passed'])
        canonical = payload[:16] + struct.pack('>Q', 0x7ff8000000000000) + payload[24:]
        self.bits.write_bytes(frame('normal', COMP, payload=canonical))
        result = self.check()
        self.assertTrue(result['csv_passed'])
        self.assertFalse(result['raw_bits']['passed'])

    def test_raw_mismatch_cannot_hide_behind_identical_csv(self):
        for offset, word, gene, field in ((0, 0, GENES[0], 'lfcShrink'),
                                          (8, 0x3fe0000000000001, GENES[0], 'lfcSEShrink'),
                                          (16, QUIET, 'g2', 'lfcShrink'), (24, SIGNAL, 'g2', 'lfcSEShrink'),
                                          (16, 0x7ff8000000000000, 'g2', 'lfcShrink'),
                                          (24, QUIET ^ 1, 'g2', 'lfcSEShrink'),
                                          (24, QUIET | (1 << 63), 'g2', 'lfcSEShrink')):
            with self.subTest(offset=offset, word=word):
                altered = bytearray(PAYLOAD)
                struct.pack_into('>Q', altered, offset, word)
                self.bits.write_bytes(frame('normal', COMP, payload=altered))
                result = self.check()
                self.assertTrue(result['csv_passed'])
                self.assertTrue(result['observer']['passed'])
                self.assertFalse(result['passed'])
                self.assertEqual(1, result['raw_bits']['different'])
                raw = result['raw_bits']['comparisons'][0]
                self.assertEqual({field: 1}, raw['by_column'])
                self.assertEqual((gene, field, f'{word:016x}'),
                                 (raw['first']['row'], raw['first']['column'], raw['first']['Java']))

    def test_bad_header_key_order_length_and_trailing_bytes(self):
        data = self.bits.read_bytes()
        for bad in (b'', b'BAD!' + data[4:], data[:6], data[:10], data[:34], data[:-1], data+b'x',
                    frame('ashr', COMP), frame('normal', 'J15_vs_T15'),
                    frame('normal', COMP, ['基因2', 'g2', 'g3']), frame('normal', COMP, GENES[::-1]),
                    frame('normal', COMP, ['基因1', 'g2', 'g2']),
                    frame('normal', COMP, GENES[:-1], PAYLOAD[:-16])):
            with self.subTest(bad=bad):
                self.bits.write_bytes(bad)
                with self.assertRaises(ValueError):
                    gate.compare_bits(self.ref, self.bits, 'normal', COMP, GENES)

    def test_invalid_r_labels_or_size_and_joint_row_loss_are_rejected(self):
        for ext, bad in (('.rows', b'g1\ng1\ng3\n'), ('.rows', b'g1\n\ng3\n'),
                         ('.cols', b'lfcSEShrink\nlfcShrink\n'), ('.cols', b'lfcShrink\nlfcShrink\n'),
                         ('.bits', PAYLOAD[:-1]), ('.bits', PAYLOAD+b'x')):
            with self.subTest(ext=ext, bad=bad):
                path = self.ref.with_suffix(ext)
                original = path.read_bytes()
                path.write_bytes(bad)
                with self.assertRaises(ValueError):
                    gate.compare_bits(self.ref, self.bits, 'normal', COMP, GENES)
                path.write_bytes(original)
        self.ref.with_suffix('.rows').write_bytes(('\n'.join(GENES[:-1])+'\n').encode())
        self.ref.with_suffix('.bits').write_bytes(PAYLOAD[:-16])
        self.bits.write_bytes(frame('normal', COMP, GENES[:-1], PAYLOAD[:-16]))
        for path in (self.csv, self.observed):
            path.write_bytes(path.read_bytes().split(b'g3,')[0])
        result = self.check()
        self.assertFalse(result['csv_passed'])
        self.assertFalse(result['raw_bits']['passed'])
        self.assertFalse(result['passed'])

    def test_wrong_csv_header_or_missing_reordered_duplicate_rows(self):
        header, a, b, c = self.csv.read_bytes().splitlines()
        for rows in ([header, a, c], [header, a, c, b], [header, a, b, b], [header, a, b, c, a],
                     [header, a, b[:-3], c], [header.replace(b'lfcSE', b'other'), a, b, c],
                     [row.rsplit(b',', 2)[0] for row in (header, a, b, c)]):
            with self.subTest(rows=rows):
                self.csv.write_bytes(b'\n'.join(rows)+b'\n')
                with self.assertRaises(ValueError):
                    gate.compare(self.ref, self.csv, 'normal')

    def test_observer_changes_even_outside_shrink_and_extra_files_fail(self):
        other = self.observed.with_name(COMP+'_results.csv')
        other.write_bytes(b'same export\r\n')
        result = self.check()
        self.assertTrue(result['csv_passed'])
        self.assertTrue(result['raw_bits']['passed'])
        self.assertFalse(result['passed'])
        self.assertEqual([other.name], result['observer']['changed'])
        other.unlink()
        self.assertFalse(self.check()['observer']['passed'])
        other.write_bytes(b'same export\n')
        for path in (self.csv.parent/'extra.csv', self.observed.parent/'extra.csv', self.bits.parent/'extra.bits'):
            path.write_bytes(b'extra')
            self.assertFalse(self.check()['passed'])
            path.unlink()


if __name__ == '__main__':
    unittest.main()
