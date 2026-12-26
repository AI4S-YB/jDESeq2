#!/usr/bin/env python3
"""Isolated fail-closed regression tests; all fixtures/logs stay in build/gate-review.

Run with Python -I. No corpus generation, shared verify/java, clean or network.
Set ACCEPTANCE_ARTIFACT_DIR to additionally test the actual built pure JAR.
"""
import csv
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT / 'build' / 'gate-review'
GATE.mkdir(parents=True, exist_ok=True)
SESSION = Path(tempfile.mkdtemp(prefix='acceptance tests-', dir=GATE))
BASH = shutil.which('bash')
if not BASH:
    raise RuntimeError('bash is required')


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding='utf-8', newline='\n')
    path.chmod(0o755)
    return path


def sh(path):
    return path.as_posix()


FAKE_JAVA = r'''
import csv
import os
from pathlib import Path
import sys
args = sys.argv[1:]
options = {'vst': '-Ddeseq2.vst=1', 'rlog': '-Ddeseq2.rlog=1',
           'poscounts': '-Ddeseq2.sizeFactors=poscounts',
           'shrink_normal': '-Ddeseq2.shrink=normal',
           'shrink_apeglm': '-Ddeseq2.shrink=apeglm'}
feature = next((key for key, value in options.items() if value in args), None)
if feature is None or any('deseq2.shrink.type' in arg for arg in args):
    sys.exit(91)
mode = os.environ.get('FAKE_MODE', 'valid')
if mode == 'javafail':
    sys.exit(37)
if mode == 'nooutput':
    sys.exit(0)
counts, out = Path(args[-2]), Path(args[-1])
with counts.open(newline='') as stream:
    data = list(csv.reader(stream))
samples, genes = data[0][1:], [row[0] for row in data[1:]]
comps = {'J15_vs_J21': [0, 1, 2, 3, 4, 5], 'T15_vs_T21': [6, 7, 8, 9, 10, 11],
         'J15_vs_T15': [0, 1, 2, 6, 7, 8], 'J21_vs_T21': [3, 4, 5, 9, 10, 11]}
suffix = {'vst': 'vst', 'rlog': 'rlog', 'poscounts': 'size_factors',
          'shrink_normal': 'shrink', 'shrink_apeglm': 'shrink'}[feature]
for i, (name, indices) in enumerate(comps.items()):
    path = out / (name + '_' + suffix + '.csv')
    if feature in ('vst', 'rlog'):
        header = ['gene'] + [samples[k] for k in indices]
        rows = [[gene] + [1.0] * 6 for gene in genes]
    elif feature == 'poscounts':
        header = ['sample', 'sizeFactors']
        rows = [[samples[k], 1.0] for k in indices]
    else:
        header = ['gene', 'lfcShrink', 'lfcSEShrink']
        values = [0.0, 1.0]
        if feature == 'shrink_normal':
            header += ['statShrink', 'pvalueShrink']
            values += [0.0, 1.0]
        rows = [[gene] + values for gene in genes]
    if feature == 'vst' and i == 0:
        if mode == 'missing':
            continue
        if mode == 'directory':
            path.mkdir()
            continue
        if mode == 'short_rows':
            rows.pop()
        if mode == 'extra_rows':
            rows.append(['unexpected_gene'] + [1.0] * 6)
        if mode == 'duplicate':
            rows[1][0] = rows[0][0]
        if mode == 'wrong_key':
            rows[0][0] = 'wrong_gene'
        if mode == 'wrong_header':
            header[1] = 'wrong_sample'
        if mode == 'ragged':
            rows[0].pop()
        if mode in ('nonnumeric', 'nan', 'infinity'):
            rows[0][1] = {'nonnumeric': 'oops', 'nan': 'NaN', 'infinity': 'Inf'}[mode]
        if mode == 'header_only':
            rows = []
    if feature == 'poscounts' and mode == 'nonpositive_sf':
        rows[0][1] = 0
    if feature == 'shrink_apeglm' and mode == 'negative_se':
        rows[0][2] = -1
    if feature == 'shrink_normal' and mode == 'invalid_p':
        rows[0][4] = 1.1
    if feature == 'shrink_normal' and mode == 'inconsistent_stat':
        rows[0][3] = 2
    if mode == 'partial_comparisons' and i > 0:
        continue
    with path.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)
'''


class ScriptGates(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp(prefix=self._testMethodName + '-', dir=SESSION))
        self.bin = self.root / 'bin'
        self.bin.mkdir()
        self.env = os.environ.copy()
        # Do not inherit the caller's feature overrides into negative controls.
        for key in list(self.env):
            if key.startswith(('FEATURE_', 'FAKE_')):
                del self.env[key]
        # Git Bash uses ':' separators even on a Windows Python host.
        inherited = self.env.get('PATH', '')
        if os.name == 'nt':
            inherited = ':'.join('/' + p[0].lower() + p[2:].replace('\\', '/')
                                 if re.match(r'^[A-Za-z]:', p) else p
                                 for p in inherited.split(';') if p)
        bin_path = sh(self.bin)
        if os.name == 'nt':
            bin_path = '/' + bin_path[0].lower() + bin_path[2:]
        self.env['PATH'] = bin_path + ':' + inherited
        self.env['FEATURE_PYTHON'] = sys.executable
        self.env['FEATURE_OUTDIR'] = sh(self.root / 'outputs')
        self.env['FIXTURE_BIN'] = sh(self.bin)
        self.counter = 0

    def run_script(self, relative, *args):
        result = subprocess.run([BASH, sh(self.root / relative), *args], cwd=SESSION,
                                env=self.env, text=True, encoding='utf-8', errors='replace',
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)
        self.counter += 1
        write(self.root / f'run-{self.counter}.log', result.stdout)
        return result

    def feature_fixture(self):
        write(self.root / 'bench/run_feature_battery.sh',
              (ROOT / 'bench/run_feature_battery.sh').read_text(encoding='utf-8'))
        write(self.root / 'verify/tests/check_feature_reference.R',
              (ROOT / 'verify/tests/check_feature_reference.R').read_text(encoding='utf-8'))
        counts = self.root / 'verify/corpus/constant_expr/counts.csv'
        write(counts, 'gene,' + ','.join(f's{i}' for i in range(12)) + '\n' +
              '\n'.join(g + ',' + ','.join(['10'] * 12) for g in ('g1', 'g2')) + '\n')
        jar = write(self.root / 'build/deseq2-pure-java.jar', 'fixture only; fake Java never loads this')
        self.env['FEATURE_JAR'] = sh(jar)
        write(self.bin / 'fake_java.py', FAKE_JAVA)
        java = write(self.bin / 'java', '#!/usr/bin/env bash\nexec "$FEATURE_PYTHON" -I "$FIXTURE_BIN/fake_java.py" "$@"\n')
        self.env['FEATURE_JAVA'] = sh(java)

    def assert_feature_failed(self, result):
        self.assertNotEqual(0, result.returncode, result.stdout)
        self.assertNotIn('FEATURE BATTERY PASSED', result.stdout)

    def test_feature_valid_and_fresh(self):
        self.feature_fixture()
        good = self.run_script('bench/run_feature_battery.sh')
        self.assertEqual(0, good.returncode, good.stdout)
        self.assertIn('PASS=5 FAIL=0', good.stdout)
        self.assertIn('R numerical parity NOT checked', good.stdout)
        self.assertEqual(20, good.stdout.count('  OUTPUT OK '))
        prior = sorted((self.root / 'outputs').rglob('*.csv'))
        contents = {path: path.read_bytes() for path in prior}
        self.env['FAKE_MODE'] = 'nooutput'
        bad = self.run_script('bench/run_feature_battery.sh')
        self.assert_feature_failed(bad)
        self.assertEqual(contents, {path: path.read_bytes() for path in prior})
        self.assertEqual(2, len(list((self.root / 'outputs').iterdir())))

    def test_feature_rejects_bad_outputs(self):
        self.feature_fixture()
        for mode in ('missing', 'directory', 'partial_comparisons', 'short_rows', 'extra_rows',
                     'duplicate', 'wrong_key', 'wrong_header', 'ragged', 'header_only',
                     'nonnumeric', 'nan', 'infinity', 'nonpositive_sf', 'negative_se',
                     'invalid_p', 'inconsistent_stat', 'javafail'):
            with self.subTest(mode=mode):
                self.env['FAKE_MODE'] = mode
                self.assert_feature_failed(self.run_script('bench/run_feature_battery.sh'))

    def test_feature_missing_inputs_or_executables(self):
        self.feature_fixture()
        self.assert_feature_failed(self.run_script('bench/run_feature_battery.sh', 'missing_case'))
        for key in ('FEATURE_JAR', 'FEATURE_JAVA', 'FEATURE_PYTHON'):
            with self.subTest(key=key):
                original = self.env[key]
                self.env[key] = sh(self.root / 'does-not-exist')
                self.assert_feature_failed(self.run_script('bench/run_feature_battery.sh'))
                self.env[key] = original
        invalid = self.bin / 'invalid-executable'
        invalid.write_bytes(b'\x7fELF\x00not-an-executable\n')
        invalid.chmod(0o755)
        self.env['FEATURE_JAVA'] = sh(invalid)
        self.assert_feature_failed(self.run_script('bench/run_feature_battery.sh'))

    def test_feature_reference_failures_propagate(self):
        self.feature_fixture()
        self.env['FEATURE_REFERENCE'] = 'r'
        self.env['FEATURE_RSCRIPT'] = sh(self.root / 'missing-Rscript')
        self.assert_feature_failed(self.run_script('bench/run_feature_battery.sh'))
        self.env['FEATURE_RSCRIPT'] = sh(write(self.bin / 'Rscript', '#!/usr/bin/env bash\nexit 29\n'))
        result = self.run_script('bench/run_feature_battery.sh')
        self.assert_feature_failed(result)
        self.assertIn('PASS=0 FAIL=5', result.stdout)

    def all_fixture(self):
        write(self.root / 'verify/run_all.sh', (ROOT / 'verify/run_all.sh').read_text(encoding='utf-8'))
        write(self.bin / 'ant', '#!/usr/bin/env bash\nexit "${ANT_RC:-0}"\n')
        write(self.bin / 'wsl.exe', '''#!/usr/bin/env bash
if [[ "$*" == *compare_results.py* ]]; then
    printf '%s\\n' "${COMPARE_SUMMARY-TOTAL PASS=3 FAIL=0 SKIP=0}"
    exit "${FAKE_COMPARE_RC:-0}"
fi
exit "${CORPUS_RC:-0}"
''')
        for name, key in (('run_ref', 'REFERENCE_RC'), ('run_java', 'JAVA_RC')):
            write(self.root / f'verify/{name}.sh', '#!/usr/bin/env bash\nexit "${' + key + ':-0}"\n')
        write(self.root / 'verify/compare_errors.sh', '''#!/usr/bin/env bash
printf '%s\\n' "${ERROR_SUMMARY-ERRTOTAL ERROPASS=2 ERRFAIL=0 ERRSKIP=0}"
exit "${FAKE_ERROR_RC:-0}"
''')
        write(self.root / 'bench/run_feature_battery.sh', '''#!/usr/bin/env bash
printf '%s\\n' "${FEATURE_SUMMARY-=== Feature battery: PASS=5 FAIL=0 ===}"
exit "${FAKE_FEATURE_RC:-0}"
''')

    def assert_all_failed(self, result):
        self.assertNotEqual(0, result.returncode, result.stdout)
        self.assertNotIn('VERIFY ALL GREEN', result.stdout)

    def test_run_all_valid(self):
        self.all_fixture()
        result = self.run_script('verify/run_all.sh')
        self.assertEqual(0, result.returncode, result.stdout)
        self.assertIn('VERIFY TOTAL PASS=10 FAIL=0 SKIP=0', result.stdout)
        self.assertIn('VERIFY ALL GREEN', result.stdout)

    def test_run_all_exit_codes_override_green_text(self):
        self.all_fixture()
        for key in ('ANT_RC', 'CORPUS_RC', 'REFERENCE_RC', 'JAVA_RC', 'COMPARE_RC', 'ERROR_RC', 'FEATURE_RC'):
            with self.subTest(stage=key):
                pipeline = key in ('COMPARE_RC', 'ERROR_RC', 'FEATURE_RC')
                env_key = 'FAKE_' + key if pipeline else key
                self.env[env_key] = '23'
                result = self.run_script('verify/run_all.sh')
                self.assert_all_failed(result)
                if pipeline:
                    self.assertIn('pipeline FAILED (exit=23)', result.stdout)
                del self.env[env_key]

    def test_run_all_rejects_skips_and_bad_summaries(self):
        self.all_fixture()
        variants = {
            'COMPARE_SUMMARY': ['', 'TOTAL PASS=0 FAIL=0 SKIP=0', 'TOTAL PASS=1 FAIL=0 SKIP=1',
                                'TOTAL PASS=1 FAIL=1 SKIP=0', 'TOTAL PASS=x FAIL=0 SKIP=0',
                                'TOTAL PASS=1 FAIL=0 SKIP=0\nTOTAL PASS=1 FAIL=0 SKIP=0'],
            'ERROR_SUMMARY': ['', 'ERRTOTAL ERROPASS=0 ERRFAIL=0 ERRSKIP=0',
                              'ERRTOTAL ERROPASS=2 ERRFAIL=0 ERRSKIP=1',
                              'ERRTOTAL ERROPASS=2 ERRFAIL=1 ERRSKIP=0',
                              'ERRTOTAL ERROPASS=x ERRFAIL=0 ERRSKIP=0',
                              'ERRTOTAL ERROPASS=2 ERRFAIL=0 ERRSKIP=0\nERRTOTAL ERROPASS=2 ERRFAIL=0 ERRSKIP=0'],
            'FEATURE_SUMMARY': ['', '=== Feature battery: PASS=0 FAIL=0 ===',
                                '=== Feature battery: PASS=4 FAIL=0 ===',
                                '=== Feature battery: PASS=4 FAIL=1 ===',
                                '=== Feature battery: PASS=x FAIL=0 ==='],
        }
        for key, values in variants.items():
            for value in values:
                with self.subTest(key=key, summary=value):
                    self.env[key] = value
                    self.assert_all_failed(self.run_script('verify/run_all.sh'))
            del self.env[key]

    def test_run_all_tee_failure(self):
        self.all_fixture()
        write(self.bin / 'tee', '#!/usr/bin/env bash\n/usr/bin/tee "$@"\nexit 42\n')
        result = self.run_script('verify/run_all.sh')
        self.assert_all_failed(result)
        self.assertIn('pipeline FAILED (exit=42)', result.stdout)


class BuildGates(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = SESSION / 'build-gates'
        cls.root.mkdir()
        for name in ('build.xml', 'build-pure-java.xml'):
            shutil.copyfile(ROOT / name, cls.root / name)
        (cls.root / 'lib').mkdir()
        for name in ('junit-4.13.2.jar', 'hamcrest-core-1.3.jar'):
            shutil.copyfile(ROOT / 'lib' / name, cls.root / 'lib' / name)
        (cls.root / 'src/main/resources').mkdir(parents=True)
        resource_dir = cls.root / 'src/main/java/org/deseq2/math'
        resource_dir.mkdir(parents=True)
        for name in ('GlibcLog.java', 'glibc_log_data.bin'):
            shutil.copyfile(ROOT / 'src/main/java/org/deseq2/math' / name, resource_dir / name)
        cls.test_path = cls.root / 'src/test/java/org/deseq2/GateProbeTest.java'

    def ant(self, name, target='test', body='org.junit.Assert.assertTrue(true);', build_file='build.xml'):
        write(self.test_path, 'package org.deseq2; public class GateProbeTest {\n'
              '@org.junit.Test public void probe() { ' + body + ' }\n}\n')
        out = self.root / name
        result = subprocess.run([BASH, '-c', 'ant -f "$1" -Dbuild.dir="$2" -Dtest.class=GateProbeTest "$3"',
                                 'gate-test', sh(self.root / build_file), sh(out), target],
                                cwd=SESSION, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                encoding='utf-8', errors='replace', timeout=120)
        write(self.root / (name + '.log'), result.stdout)
        return result, out

    def test_single_console_summary_and_failure_gate(self):
        for build_file in ('build.xml', 'build-pure-java.xml'):
            for target in ('test', 'test-single'):
                with self.subTest(build_file=build_file, target=target):
                    name = build_file + '-' + target
                    result, out = self.ant(name, target=target, build_file=build_file)
                    self.assertEqual(0, result.returncode, result.stdout)
                    self.assertEqual(1, result.stdout.count('Tests run:'), result.stdout)
                    self.assertTrue(list((out / 'reports').glob('*.txt')))
                    if target == 'test':
                        self.assertTrue(list((out / 'reports').glob('*.xml')))
                    for mode, body in (('failure', 'org.junit.Assert.fail("intentional gate failure");'),
                                       ('error', 'throw new IllegalStateException("intentional gate error");')):
                        failed, _ = self.ant(name + '-' + mode, target, body, build_file)
                        self.assertNotEqual(0, failed.returncode, failed.stdout)
                        self.assertIn('BUILD FAILED', failed.stdout)

    def test_copy_resource_and_missing_resource_failure(self):
        result, out = self.ant('resource-copy', target='compile')
        self.assertEqual(0, result.returncode, result.stdout)
        relative = Path('org/deseq2/math/glibc_log_data.bin')
        self.assertEqual((self.root / 'src/main/java' / relative).read_bytes(),
                         (out / 'classes' / relative).read_bytes())
        # Move only our fixture resource; never touch the actual source resource.
        original = self.root / 'src/main/java' / relative
        missing = original.with_suffix('.missing')
        original.rename(missing)
        try:
            result, _ = self.ant('resource-missing', target='compile')
            self.assertNotEqual(0, result.returncode, result.stdout)
            self.assertIn('BUILD FAILED', result.stdout)
        finally:
            missing.rename(original)


class ArtifactGate(unittest.TestCase):
    def test_external_cwd_and_missing_resource_jar(self):
        artifact_dir = os.environ.get('ACCEPTANCE_ARTIFACT_DIR')
        if not artifact_dir:
            self.skipTest('actual artifact not requested; set ACCEPTANCE_ARTIFACT_DIR')
        artifact_dir = Path(artifact_dir)
        jar = artifact_dir / 'deseq2-pure-java.jar'
        probe = artifact_dir / 'resource-test/classes'
        self.assertTrue(jar.is_file(), jar)
        self.assertTrue((probe / 'GlibcLogResourceProbe.class').is_file(), probe)
        resource = 'org/deseq2/math/glibc_log_data.bin'
        bad_jar = SESSION / 'missing-resource.jar'
        with zipfile.ZipFile(jar) as source, zipfile.ZipFile(bad_jar, 'w') as dest:
            self.assertEqual((ROOT / 'src/main/java' / resource).read_bytes(), source.read(resource))
            for info in source.infolist():
                if info.filename != resource:
                    dest.writestr(info, source.read(info.filename))
        cwd = SESSION / 'external-cwd'
        cwd.mkdir()
        for label, candidate, expected in (('present', jar, 0), ('missing', bad_jar, 1)):
            result = subprocess.run(['java', '-cp', str(probe) + os.pathsep + str(candidate),
                                     'GlibcLogResourceProbe'], cwd=cwd,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True, encoding='utf-8', errors='replace', timeout=30)
            write(SESSION / ('jar-resource-' + label + '.log'), result.stdout)
            if expected == 0:
                self.assertEqual(0, result.returncode, result.stdout)
                self.assertIn('JAR RESOURCE PASS', result.stdout)
            else:
                self.assertNotEqual(0, result.returncode, result.stdout)
                self.assertIn('glibc table is not supplied by the JAR', result.stdout)


if __name__ == '__main__':
    print('TEST_ARTIFACT_DIR=' + str(SESSION), flush=True)
    unittest.main(verbosity=2)
