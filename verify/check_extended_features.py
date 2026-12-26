#!/usr/bin/env python3
"""Strict extension gate: R binary64 vs Java CSV and pre-export shrink arrays.

The three shrink methods must also reproduce every CSV in a second, observed
process using the same JAR. Only LFC and SE are R shrink outputs; normal's
extra diagnostic columns are checked for schema and observer stability only.
"""
import argparse
import collections
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import struct
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
COMPARISONS = {'J15_vs_J21': (0, 1, 2, 3, 4, 5), 'T15_vs_T21': (6, 7, 8, 9, 10, 11),
               'J15_vs_T15': (0, 1, 2, 6, 7, 8), 'J21_vs_T21': (3, 4, 5, 9, 10, 11)}
SHRINK = ('normal', 'apeglm', 'ashr')
SHRINK_FIELDS = ('lfcShrink', 'lfcSEShrink')
R_NA = (bytes.fromhex('7ff00000000007a2'), bytes.fromhex('7ff80000000007a2'))
FEATURES = {'vst': ('matrix', 'vst'), 'rlog': ('matrix', 'rlog'), 'fpm': ('matrix', 'fpm'),
            'normTransform': ('matrix', 'normTransform'), 'poscounts': ('poscounts', 'size_factors'),
            **{method: (method, 'shrink') for method in SHRINK}}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def regular(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError('missing regular file: ' + str(path))
    return path


def inventory(directory, expected):
    if directory.is_symlink() or not directory.is_dir():
        raise ValueError('missing real directory: ' + str(directory))
    actual = {regular(p).name for p in directory.iterdir()}
    if actual != expected:
        raise ValueError(f'wrong inventory in {directory}: missing={sorted(expected-actual)}, '
                         f'unexpected={sorted(actual-expected)}')


def read_reference(ref, feature, genes, samples=None):
    keys = regular(ref.with_suffix('.rows')).read_text(encoding='utf-8').splitlines()
    fields = regular(ref.with_suffix('.cols')).read_text(encoding='utf-8').splitlines()
    raw = regular(ref.with_suffix('.bits')).read_bytes()
    for labels in (keys, fields):
        if not labels or not all(labels) or len(set(labels)) != len(labels):
            raise ValueError('empty or duplicate R labels: ' + str(ref))
    if len(raw) != len(keys)*len(fields)*8:
        raise ValueError('truncated or trailing R payload: ' + str(ref))
    # Anchor both producers to the locked input, not just to one another.
    expected_keys = samples if feature == 'poscounts' else genes
    expected_fields = ('sizeFactors',) if feature == 'poscounts' else samples
    if feature in SHRINK:
        expected_fields = SHRINK_FIELDS
    if expected_keys is not None and keys != list(expected_keys):
        raise ValueError('wrong R row set or order: ' + str(ref))
    if expected_fields is not None and fields != list(expected_fields):
        raise ValueError('wrong R columns or order: ' + str(ref))
    return keys, fields, raw


def compare(ref, csv_path, feature, genes=None, samples=None):
    keys, fields, raw = read_reference(ref, feature, genes, samples)
    with regular(csv_path).open(encoding='utf-8', newline='') as stream:
        data = list(csv.reader(stream, strict=True))
    header = ['sample' if feature == 'poscounts' else 'gene', *fields]
    if feature == 'normal':
        header.extend(['statShrink', 'pvalueShrink'])
    if not data or data[0] != header or any(len(r) != len(header) for r in data[1:]):
        raise ValueError('wrong Java schema: ' + str(csv_path))
    if [r[0] for r in data[1:]] != keys:
        raise ValueError('wrong Java row set or order: ' + str(csv_path))
    first = None
    bad = 0
    max_abs = 0.0
    for i, row in enumerate(data[1:]):
        for j, col in enumerate(fields):
            offset = 8 * (i * len(fields) + j)
            wanted = raw[offset:offset+8]
            token = row[1+j]
            # NA is a text category, not a fabricated binary64 word. Both R NA
            # payloads require the literal NA; the raw gate distinguishes them.
            r = struct.unpack('>d', wanted)[0]
            special = None
            if wanted in R_NA:
                special = 'NA'
            elif feature in SHRINK and not math.isfinite(r):
                special = 'NaN' if math.isnan(r) else ('Inf' if r > 0 else '-Inf')
            if special is not None or token == 'NA':
                if token == special:
                    continue
                actual = token
            else:
                value = float(token)
                word = struct.pack('>d', value)
                if word == wanted:
                    continue
                actual = word.hex()
                if math.isfinite(value) and math.isfinite(r):
                    max_abs = max(max_abs, abs(value-r))
            bad += 1
            if first is None:
                first = {'row': keys[i], 'column': col, 'R': wanted.hex(), 'Java': actual, 'Java_text': token}
    return {'rows': len(keys), 'values': len(raw)//8, 'different': bad, 'first': first,
            'max_abs_finite': max_abs, 'passed': bad == 0,
            'java_sha256': digest(csv_path), 'r_payload_sha256': hashlib.sha256(raw).hexdigest()}


def read_bits(path, method, comparison, keys):
    data = regular(path).read_bytes()
    if data[:8] != b'ES01' + struct.pack('>I', len(keys)):
        raise ValueError('wrong shrink bit header or row count: ' + str(path))
    pos = 8
    for key in (method, comparison, *keys):
        label = key.encode('utf-8')
        expected = struct.pack('>I', len(label)) + label
        if data[pos:pos+len(expected)] != expected:
            raise ValueError(f'truncated or wrong shrink bit key/order at {key!r}: {path}')
        pos += len(expected)
    if len(data) != pos + 8 * len(keys) * len(SHRINK_FIELDS):
        raise ValueError('truncated or trailing shrink bit payload: ' + str(path))
    return data[pos:]


def compare_bits(ref, path, method, comparison, genes):
    keys, fields, raw = read_reference(ref, method, genes)
    actual = read_bits(path, method, comparison, keys)
    first = None
    differences = collections.Counter()
    missing = collections.Counter()
    # Do not pass either side through a floating-point conversion, even for NaNs.
    for offset in range(0, len(raw), 8):
        wanted, word = raw[offset:offset+8], actual[offset:offset+8]
        if wanted in R_NA:
            missing[wanted.hex()] += 1
        if wanted != word:
            row, col = divmod(offset//8, len(fields))
            differences[fields[col]] += 1
            if first is None:
                first = {'row': keys[row], 'column': fields[col], 'R': wanted.hex(), 'Java': word.hex()}
    return {'rows': len(keys), 'values': len(raw)//8, 'different': sum(differences.values()),
            'by_column': dict(differences), 'first': first, 'reference_na': dict(missing), 'passed': raw == actual,
            'java_sha256': digest(path), 'java_payload_sha256': hashlib.sha256(actual).hexdigest(),
            'r_payload_sha256': hashlib.sha256(raw).hexdigest()}


def compare_exports(direct, observed):
    expected = {f'{comp}_{suffix}.csv' for comp in COMPARISONS
                for suffix in ('results', 'dispersions', 'size_factors', 'shrink')}
    inventory(direct, expected)
    inventory(observed, expected)
    files = {name: {'direct_sha256': digest(direct/name), 'observed_sha256': digest(observed/name)}
             for name in sorted(expected)}
    changed = [name for name, hashes in files.items() if hashes['direct_sha256'] != hashes['observed_sha256']]
    return {'passed': not changed, 'changed': changed, 'files': files}


def checked(func, *args):
    try:
        return func(*args)
    except (OSError, ValueError, csv.Error) as exc:
        return {'passed': False, 'error': str(exc)}


def summarize(rows):
    values = sum(r.get('values', 0) for r in rows)
    different = sum(r.get('different', 0) for r in rows)
    ok = len(rows) == len(COMPARISONS) and all(r['passed'] for r in rows) and values > 0
    return {'comparisons': rows, 'values': values, 'different': different, 'passed': ok,
            'invalid': sum('error' in row for row in rows)}


def check_feature(out, feature, genes, samples):
    directory, suffix = FEATURES[feature]
    rows, raw_rows = [], []
    bits = out/(feature+'-bits')
    for comp, indices in COMPARISONS.items():
        ref = out/'R'/f'{comp}-{feature}'
        part = checked(compare, ref, out/directory/f'{comp}_{suffix}.csv', feature, genes,
                       [samples[i] for i in indices])
        rows.append({'comparison': comp, **part})
        if feature in SHRINK:
            raw = checked(compare_bits, ref, bits/f'{comp}.bits', feature, comp, genes)
            raw_rows.append({'comparison': comp, **raw})
    result = summarize(rows)
    if feature in SHRINK:
        raw = summarize(raw_rows)
        try:
            inventory(bits, {f'{comp}.bits' for comp in COMPARISONS})
        except (OSError, ValueError) as exc:
            raw.update(passed=False, error=str(exc))
        observer = checked(compare_exports, out/directory, out/(feature+'-observed'))
        result.update(csv_passed=result['passed'], raw_bits=raw, observer=observer,
                      passed=result['passed'] and raw['passed'] and observer['passed'])
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jar', type=Path, required=True)
    ap.add_argument('--case', required=True, choices=('constant_expr', 'high_count', 'sparse_peaks', 'tiny_rand'))
    ap.add_argument('--data-root', type=Path, default=ROOT)
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    jar = args.jar.resolve(strict=True)
    relative = f'verify/corpus/{args.case}/counts.csv'
    counts = (args.data_root/relative).resolve(strict=True)
    oracle = ROOT/'verify/oracle/extended_features.R'
    checker = ROOT/'verify/oracle/ExtendedShrinkBits.java'
    lock = ROOT/'verify/config/strict-corpus-lock.json'
    initial = {str(path): digest(path) for path in (jar, counts, oracle, checker, lock, Path(__file__).resolve())}
    if initial[str(counts)] != json.loads(lock.read_bytes())['files'][relative]:
        raise ValueError('input does not match the frozen corpus')
    with counts.open(encoding='utf-8', newline='') as stream:
        data = list(csv.reader(stream, strict=True))
    samples, genes = data[0][1:], [row[0] for row in data[1:]]
    out = args.out.absolute()
    if os.pathsep in str(jar) or os.pathsep in str(out):
        raise ValueError('JAR and checker paths cannot contain a Java classpath separator')
    out.mkdir()
    reference = out/'R'
    reference.mkdir()
    classes = out/'checker'
    classes.mkdir()
    env = dict(os.environ, TZ='UTC', LC_ALL='C.UTF-8', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    for key in ('JAVA_TOOL_OPTIONS', 'JDK_JAVA_OPTIONS', 'JDK_JAVAC_OPTIONS', '_JAVA_OPTIONS',
                'CLASSPATH', 'LD_PRELOAD'):
        env.pop(key, None)
    commands = {'R': ['Rscript', '--vanilla', str(oracle), str(counts), str(reference)],
                'compile': ['javac', '--release', '11', '-proc:none', '-implicit:none', '-encoding', 'UTF-8',
                            '-cp', str(jar), '-d', str(classes), str(checker)]}
    options = {'matrix': ['-Ddeseq2.vst=1', '-Ddeseq2.rlog=1', '-Ddeseq2.norm=1'],
               'poscounts': ['-Ddeseq2.sizeFactors=poscounts'],
               **{method: ['-Ddeseq2.shrink=' + method] for method in SHRINK}}
    for name, params in options.items():
        jvm = ['java', '-Xmx4g', *params, '-cp']
        commands[name] = [*jvm, str(jar), 'org.deseq2.DESeqAnalysis', str(counts), str(out/name)]
        if name in SHRINK:
            bits = out/(name+'-bits')
            bits.mkdir()
            observed = name+'-observed'
            commands[observed] = [*jvm, str(jar) + os.pathsep + str(classes), 'org.deseq2.ExtendedShrinkBits',
                                  str(counts), str(out/observed), str(bits)]
    stages = []
    for name, cmd in commands.items():
        if digest(jar) != initial[str(jar)]:
            raise ValueError('candidate JAR changed before ' + name)
        with (out/(name+'.log')).open('xb') as log:
            rc = subprocess.run(cmd, cwd=out, env=env, stdout=log, stderr=subprocess.STDOUT, timeout=600).returncode
        stages.append({'name': name, 'command': cmd, 'exit_code': rc})
        if rc:
            print('PRODUCER FAIL', name, rc, out/(name+'.log'), file=sys.stderr)
    results = {}
    for feature in FEATURES:
        result = check_feature(out, feature, genes, samples)
        results[feature] = result
        extra = []
        if feature in SHRINK:
            raw = result['raw_bits']
            extra = ['raw_values', raw['values'], 'raw_different', raw['different'], 'raw_invalid', raw['invalid'],
                     'observer_outputs_identical', result['observer']['passed']]
        print('EXTENSION', feature, 'PASS' if result['passed'] else 'FAIL', 'values', result['values'],
              'different', result['different'], 'invalid', result['invalid'], *extra)
    unchanged = all(digest(Path(p)) == sha for p, sha in initial.items())
    passed = unchanged and not any(r['exit_code'] for r in stages) and all(r['passed'] for r in results.values())
    report = {'scope': 'R raw vs Java CSV (8 features) and pre-export LFC/SE (3 shrink methods)',
              'case': args.case, 'jar_sha256': initial[str(jar)], 'inputs': initial, 'unchanged': unchanged,
              'stages': stages, 'results': results, 'passed': passed}
    (out/'extended.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    return 0 if passed else 1


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, OSError, csv.Error, subprocess.SubprocessError) as exc:
        sys.exit('EXTENDED FEATURE FAIL: ' + str(exc))
