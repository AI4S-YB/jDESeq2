#!/usr/bin/env python3
"""verify/fetch_dependencies.py: only a file that hashes to the lock is ever kept."""
import importlib.util
import tempfile
from pathlib import Path
import unittest

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('fetch_dependencies', HERE.parent / 'fetch_dependencies.py')
fetch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fetch)


class FetchDependenciesTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.lib = Path(self.temp.name)

    def test_the_lock_names_eight_jars_with_maven_coordinates(self):
        jars = fetch.required()
        self.assertEqual(len(jars), 8)
        for name, (group, artifact, version, digest) in jars.items():
            self.assertTrue(name.endswith(f'-{version}.jar'), name)    # local names may carry a prefix
            self.assertEqual(len(digest), 64)
            self.assertTrue(group and version)

    def test_a_matching_file_is_kept_and_reused(self):
        target = self.lib / 'a.jar'
        state = fetch.install(target, fetch.sha(b'good'), lambda path: path.write_bytes(b'good'))
        self.assertEqual(state, 'verified')
        self.assertEqual(sorted(p.name for p in self.lib.iterdir()), ['a.jar'])
        self.assertEqual(fetch.install(target, fetch.sha(b'good'), lambda path: self.fail('must not fetch')), 'present')

    def test_a_wrong_file_is_discarded_and_leaves_nothing_behind(self):
        target = self.lib / 'a.jar'
        with self.assertRaises(ValueError):
            fetch.install(target, fetch.sha(b'good'), lambda path: path.write_bytes(b'evil'))
        self.assertEqual(list(self.lib.iterdir()), [])
        target.write_bytes(b'old')
        with self.assertRaises(ValueError):
            fetch.install(target, fetch.sha(b'good'), lambda path: path.write_bytes(b'evil'))
        self.assertEqual(target.read_bytes(), b'old')
        self.assertEqual([p.name for p in self.lib.iterdir()], ['a.jar'])

    def test_a_failed_transfer_leaves_no_partial_file(self):
        def broken(path):
            path.write_bytes(b'partial')
            raise OSError('connection lost')
        with self.assertRaises(OSError):
            fetch.install(self.lib / 'a.jar', fetch.sha(b'good'), broken)
        self.assertEqual(list(self.lib.iterdir()), [])


if __name__ == '__main__':
    unittest.main()
