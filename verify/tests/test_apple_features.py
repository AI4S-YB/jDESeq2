#!/usr/bin/env python3
"""Negative controls for the apple107 gate, without Java or R dependencies."""
import importlib.util
from pathlib import Path
import struct
import tempfile
import unittest

spec = importlib.util.spec_from_file_location('apple', Path(__file__).resolve().parents[1]/'check_apple_features.py')
gate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gate)
GENES = ['sparse', 'all_zero']
SAMPLES = ['B1', 'B2', 'B3', 'K1', 'K2', 'K3']
NA, QUIET = gate.ext.R_NA
NAN = bytes.fromhex('7ff8000000000000')


def bits(*values):
    return b''.join(v if isinstance(v, bytes) else struct.pack('>d', v) for v in values)


class AppleFeaturesTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)
        (self.out/'R').mkdir()

    def reference(self, name, fields, payload, keys=GENES):
        prefix = self.out/'R'/f'{gate.COMP}-{name}'
        prefix.with_suffix('.rows').write_text('\n'.join(keys)+'\n', encoding='utf-8')
        prefix.with_suffix('.cols').write_text('\n'.join(fields)+'\n', encoding='utf-8')
        prefix.with_suffix('.bits').write_bytes(payload)
        return prefix

    def export(self, name, fields, rows, key='gene'):
        directory, suffix = gate.FEATURES[name]
        path = self.out/directory/f'{gate.COMP}_{suffix}.csv'
        path.parent.mkdir(exist_ok=True)
        path.write_text(','.join([key, *fields])+'\n'+'\n'.join(rows)+'\n', encoding='utf-8')
        return path

    def check(self, name):
        return gate.check_feature(self.out, name, GENES, SAMPLES)

    def test_locked_sample_order_control_first_and_no_annotation_switch(self):
        counts, info = self.out/'counts.csv', self.out/'sample_info.csv'
        counts.write_text('gene_id,'+','.join(SAMPLES)+'\nsparse,2,0,0,8,4,6\nall_zero,0,0,0,0,0,0\n')
        good = 'sample,group\nB1,BLO\nB2,BLO\nB3,BLO\nK1,KID\nK2,KID\nK3,KID\n'
        info.write_text(good)
        self.assertEqual((GENES, SAMPLES, {2: 1, 6: 1}), gate.input_keys(counts, info))
        for other in (good.replace('BLO', 'KID'), good.replace('B1', 'B2'), good.replace('B3,BLO\n', '')):
            info.write_text(other)
            with self.assertRaises(ValueError):
                gate.input_keys(counts, info)
        info.write_text(good)
        (self.out/'annotation.csv').touch()
        with self.assertRaises(ValueError):
            gate.input_keys(counts, info)

    def test_matrix_binary64_and_full_gene_sample_order(self):
        for name in ('vst', 'rlog', 'fpm', 'normTransform'):
            with self.subTest(name=name):
                ref = self.reference(name, SAMPLES, bits(-0.0, 1, NA, NAN, 4, 5, *range(6)))
                rows = ['sparse,-0,1,NA,NaN,4,5', 'all_zero,0,1,2,3,4,5']
                self.export(name, SAMPLES, rows)
                self.assertTrue(self.check(name)['passed'])
                for bad in ('0,1,NA,NaN', '-0,1.0000000000000002,NA,NaN', '-0,1,NaN,NaN',
                            '-0,1,NA,NA', '-0,1,,NaN', '-0,1,NA,nan'):
                    self.export(name, SAMPLES, ['sparse,'+bad+',4,5', rows[1]])
                    self.assertEqual(1, self.check(name)['different'])
                self.export(name, SAMPLES[::-1], rows)
                self.assertFalse(self.check(name)['passed'])
                self.export(name, SAMPLES, rows[::-1])
                self.assertFalse(self.check(name)['passed'])
                self.export(name, SAMPLES, rows[:1])
                ref.with_suffix('.rows').write_text('sparse\n')
                ref.with_suffix('.bits').write_bytes(bits(-0.0, 1, NA, NAN, 4, 5))
                self.assertFalse(self.check(name)['passed'])  # common row loss is still wrong

    def test_poscounts_has_six_ordered_sample_keys_not_gene_keys(self):
        self.reference('poscounts', ['sizeFactors'], bits(*range(6)), SAMPLES)
        rows = [f'{s},   {i}' for i, s in enumerate(SAMPLES)]
        self.export('poscounts', ['sizeFactors'], rows, 'sample')
        self.assertTrue(self.check('poscounts')['passed'])
        self.export('poscounts', ['sizeFactors'], rows[::-1], 'sample')
        self.assertFalse(self.check('poscounts')['passed'])

    def test_plot_ma_numeric_missing_and_significance_are_independent(self):
        fields = gate.PLOTS['plotMA']
        ref = self.reference('plotMA', fields, bits(1, -1, .5, -2, .04, .1, 0, 0, NA, NA, NA, NA, NA, 0))
        rows = ['sparse,1,-1,0.5,-2,0.04,0.1,false', 'all_zero,0,NA,NA,NA,NA,NA,false']
        self.export('plotMA', fields, rows)
        self.assertTrue(self.check('plotMA')['passed'])
        self.export('plotMA', fields, [rows[0].replace('false', 'true'), rows[1].replace(',NA,', ',NaN,', 1)])
        result = self.check('plotMA')
        self.assertEqual({'false->true': 1, 'NA->NaN': 1}, result['by_kind'])
        self.assertEqual('significant(alpha=0.1)', result['first']['column'])
        ref.with_suffix('.error').write_text('R ERROR plotMA: native failure')
        self.assertIn('native failure', self.check('plotMA')['error'])

    def test_dispersion_missing_flag_is_not_false_or_blank(self):
        fields = gate.PLOTS['plotDispEsts']
        self.reference('plotDispEsts', fields, bits(1, .5, .75, .25, 1, 0, NA, NA, NA, NA))
        for flag in ('NA', 'false', '0', 'FALSE', 'NaN', ''):
            self.export('plotDispEsts', fields, ['sparse,1,0.5,0.75,0.25,true', 'all_zero,0,NA,NA,NA,'+flag])
            result = self.check('plotDispEsts')
            self.assertEqual(flag == 'NA', result['passed'])
            if flag != 'NA':
                self.assertEqual({'dispOutlier': 1}, result['by_column'])

    def test_shrink_probe_and_normal_diagnostics_are_required(self):
        for name in gate.ext.SHRINK:
            with self.subTest(name=name):
                fields = gate.ext.SHRINK_FIELDS
                payload = bits(1, QUIET, NA, NA)
                self.reference(name, fields, payload)
                rows = ['sparse,1,NA', 'all_zero,NA,NA']
                if name == 'normal':
                    self.reference('normalDiagnostics', gate.DIAGNOSTICS, bits(2, .04, NA, NA))
                    fields += gate.DIAGNOSTICS
                    rows = [rows[0]+',2,0.04', rows[1]+',NA,NA']
                path = self.export(name, fields, rows)
                observed = self.out/(name+'-observed')
                observed.mkdir()
                (observed/path.name).write_bytes(path.read_bytes())
                for directory in (observed, path.parent):
                    for filename in gate.names(gate.CORE):
                        (directory/filename).write_bytes(b'unchanged')
                raw = self.out/(name+'-bits')/(gate.COMP+'.bits')
                raw.parent.mkdir()
                prefix = b'ES01'+struct.pack('>I', len(GENES))
                for key in (name, gate.COMP, *GENES):
                    prefix += struct.pack('>I', len(key.encode())) + key.encode()
                raw.write_bytes(prefix+payload)
                self.assertTrue(self.check(name)['passed'])
                raw.write_bytes(prefix+payload.replace(QUIET, NAN))
                result = self.check(name)
                self.assertTrue(result['csv_passed'])
                self.assertFalse(result['passed'])
                self.assertEqual('lfcSEShrink', result['raw_bits']['first']['column'])
                raw.write_bytes(prefix+payload)
                if name == 'normal':
                    for p in (path, observed/path.name):
                        p.write_bytes(p.read_bytes().replace(b',0.04', b',0.05'))
                    result = self.check(name)
                    self.assertTrue(result['lfc_se_passed'])
                    self.assertFalse(result['passed'])
                    self.assertEqual({'pvalueShrink': 1}, result['diagnostics']['by_column'])
                (observed/(gate.COMP+'_results.csv')).write_bytes(b'changed')
                self.assertFalse(self.check(name)['observer']['passed'])


if __name__ == '__main__':
    unittest.main()
