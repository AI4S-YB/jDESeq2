#!/usr/bin/env python3
"""The resident benchmark must not admit startup, invalid or partial timings."""
import importlib.util
from pathlib import Path
import unittest

spec = importlib.util.spec_from_file_location('warm', Path(__file__).with_name('run_warm_core.py'))
warm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(warm)


def pairs():
    return [{'phase': 'warmup' if i < 5 else 'measured', 'index': i,
             'runs': {'R': {'fit': 100 if i < 5 else 4, 'write': 1},
                      'Java': {'fit': 1, 'write': 1}}, 'byte_check': {'passed': True}}
            for i in range(25)]


class ResidentBenchmarkTest(unittest.TestCase):
    def test_separate_clock_domains_exclude_warmups(self):
        data = warm.summary(pairs())
        self.assertEqual(data['pairs'], 20)
        self.assertEqual(data['fit']['Java_over_R']['median'], .25)
        self.assertEqual(data['write']['R']['median'], 1)
        self.assertEqual(data['fit_plus_write']['Java_over_R']['p95'], .4)

    def test_intervals_and_outlier_positions_are_reported_and_repeatable(self):
        data = pairs()
        data[10]['runs']['R']['fit'] = 50   # the sixth measured pair
        first, second = warm.summary(data), warm.summary(data)
        self.assertEqual(first, second)
        self.assertEqual(first['fit']['R']['tukey_outlier_pairs'], [6])
        self.assertEqual(first['fit']['Java']['tukey_outlier_pairs'], [])
        for stage in ('fit', 'write', 'fit_plus_write'):
            for side in ('R', 'Java', 'Java_over_R'):
                self.assertEqual(len(first[stage][side]['median_ci95']), 2)
                self.assertEqual(len(first[stage][side]['p95_ci95']), 2)

    def test_incomplete_or_failed_warmup_is_not_discarded(self):
        data = pairs()
        with self.assertRaises(warm.fair.GateError):
            warm.summary(data[1:])
        data[0]['byte_check']['passed'] = False
        with self.assertRaises(warm.fair.GateError):
            warm.summary(data)

    def test_fails_on_malformed_or_out_of_order_measurements(self):
        for value in (0, -1, float('nan'), float('inf'), 601):
            data = pairs()
            data[10]['runs']['R']['fit'] = value
            with self.assertRaises(warm.fair.GateError):
                warm.summary(data)
        data = pairs()
        data[9], data[10] = data[10], data[9]
        with self.assertRaises(warm.fair.GateError):
            warm.summary(data)
        data = pairs()
        del data[-1]['runs']['Java']['write']
        with self.assertRaises(warm.fair.GateError):
            warm.summary(data)


if __name__ == '__main__':
    unittest.main()
