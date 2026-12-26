#!/usr/bin/env python3
"""Fail-closed checks of original workflow bit and byte evidence; no R needed."""
import importlib.util
from pathlib import Path
import struct
import tempfile
import unittest

PATH = Path(__file__).resolve().parents[1] / 'check_original_workflow.py'
spec = importlib.util.spec_from_file_location('workflow', PATH)
workflow = importlib.util.module_from_spec(spec)
spec.loader.exec_module(workflow)


class WorkflowContractTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.r = root / 'R'
        self.j = root / 'Java'
        self.r.mkdir()
        self.j.mkdir()
        self.ref = self.r / 'x.bits'
        self.java = self.j / 'x.bits'
        self.raw = (b'DA01' + struct.pack('>II', 1, 1) + b'g' +
                    struct.pack('>dddQQ', 6, -0.0, .1, 0x7ff00000000007a2, 0x7ff00000000007a2))
        self.rows = [['g', '6', '0', '.1', 'NA', 'NA']]
        self.ref.write_bytes(self.raw)

    def test_missing_signed_zero_and_one_bit_are_observable(self):
        self.java.write_bytes(self.raw)
        self.assertTrue(workflow.compare_bits(self.ref, self.java, self.rows)['passed'])
        for offset, mask, column in ((-32, 128, 'log2FoldChange'), (-17, 1, 'lfcSE'), (-9, 1, 'pvalue')):
            with self.subTest(column=column):
                altered = bytearray(self.raw)
                altered[offset] ^= mask
                self.java.write_bytes(altered)
                result = workflow.compare_bits(self.ref, self.java, self.rows)
                self.assertFalse(result['passed'])
                self.assertEqual(result['different_bits'], {column: 1})
        self.java.write_bytes(self.raw[:-8] + struct.pack('>Q', 0x7ff8000000000000))
        self.assertEqual(workflow.compare_bits(self.ref, self.java, self.rows)['different_bits'], {'padj': 1})

    def test_bad_key_header_and_truncation_are_rejected(self):
        for data in (b'', b'ZZZZ' + self.raw[4:], self.raw[:9], self.raw[:-1], self.raw + b'x',
                     self.raw[:12] + b'x' + self.raw[13:]):
            with self.subTest(data=data):
                self.java.write_bytes(data)
                with self.assertRaises(ValueError):
                    workflow.compare_bits(self.ref, self.java, self.rows)

    def test_timestamp_is_not_excluded_and_extra_files_are_reported(self):
        name = 'a_vs_b_MAplot.pdf'
        data = b'%PDF-1.4\n/CreationDate (D:20000101000000)\n/ModDate (D:20000101000000)\n%%EOF\n'
        (self.r / name).write_bytes(data)
        (self.j / name).write_bytes(data.replace(b'20000101000000', b'20000101000001', 1))
        result, extra = workflow.compare_files(self.r, self.j, {name})
        self.assertFalse(result[name]['passed'])
        self.assertEqual(['x.bits'], extra['R'])
        workflow.check_pdf_clock(self.r / name, b'20000101000000')
        with self.assertRaises(ValueError):
            workflow.check_pdf_clock(self.j / name, b'20000101000000')

    def test_empty_full_table_does_not_pass(self):
        name = 'a_vs_b_results.all.xls'
        header = ('\t'.join(workflow.TABLE_COLUMNS) + '\n').encode()
        for directory in (self.r, self.j):
            (directory / name).write_bytes(header)
        result, _ = workflow.compare_files(self.r, self.j, {name})
        self.assertFalse(result[name]['passed'])


if __name__ == '__main__':
    unittest.main()
