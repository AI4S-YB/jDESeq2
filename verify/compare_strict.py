#!/usr/bin/env python3
"""Fail-closed checks of the current numeric corpus (not the full release profile).

--level numeric: ordered keys, NA/NaN/Inf categories and binary64 values.
--level bytes: the same checks plus literal file bytes (default).
CSV padding/quotes are parsed only at the numeric layer; original bytes are
never rewritten. Signed zeros are distinct. This gate does not cover PDFs,
optional feature outputs, runtime backend or performance.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import pathlib
import struct
import sys

CASES = tuple(('all_zero_heavy apple107 apple128 apple145 apple85 apple_factorial '
               'big_effect borderline constant_expr extreme_libsize '
               'fuzz_01 fuzz_02 fuzz_03 fuzz_04 fuzz_05 fuzz_06 fuzz_07 fuzz_08 fuzz_09 fuzz_10 '
               'high_count high_disp litchi_real litchi_sub mid_scale poisson_pure rep7x7 '
               'single_count sparse_peaks tiny_rand').split())
COMPS = ('J15_vs_J21', 'T15_vs_T21', 'J15_vs_T15', 'J21_vs_T21')
TEXT_COLUMNS = {'gene', 'sample', 'dispOutlier'}


def expected_inputs(case):
    names = ['counts.csv']
    if case.startswith('apple') or case == 'rep7x7':
        names.append('sample_info.csv')
    if case == 'apple_factorial':
        names.append('annotation.csv')
    return names


def expected_files(case):
    if case == 'apple_factorial':
        return ['lrt_' + x + '.csv' for x in ('genotype', 'stage', 'interaction')]
    comps = ('KID_vs_BLO',) if case.startswith('apple') else ('T_vs_C',) if case == 'rep7x7' else COMPS
    return [c + '_' + suffix + '.csv' for c in comps
            for suffix in ('results', 'dispersions', 'size_factors')]


def frozen_files(code_root):
    """Load the frozen corpus only if its inventory covers the entire gate."""
    path = code_root / 'verify/config/strict-corpus-lock.json'
    lock = json.loads(path.read_bytes())
    inputs = {f'verify/corpus/{case}/{name}' for case in CASES for name in expected_inputs(case)}
    refs = {f'verify/corpus/{case}/ref/{name}' for case in CASES for name in expected_files(case)}
    if lock['schema'] != 1 or set(lock['files']) != inputs | refs:
        raise ValueError('Incomplete or unexpected inventory in ' + str(path))
    return lock, inputs, refs


def verify_hashes(root, expected):
    for relative, digest in sorted(expected.items()):
        path = root / relative
        if not path.is_file() or path.is_symlink():
            raise ValueError('Missing regular input/reference: ' + str(path))
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != digest:
            raise ValueError(f'Frozen hash mismatch: {relative}: expected {digest}, got {actual}')


def numeric_token(value):
    v = value.strip()
    if v in ('', 'NA'): return ('NA',)
    if v in ('NaN', 'nan'): return ('NaN',)
    x = float(v)
    if math.isnan(x): return ('NaN',)
    return ('double', struct.pack('>d', x).hex())


def table(raw):
    rows = list(csv.reader(io.StringIO(raw.decode('utf-8'), newline='')))
    if len(rows) < 2: raise ValueError('empty header or table')
    header = [v.strip() for v in rows[0]]
    if len(set(header)) != len(header): raise ValueError('duplicate column')
    body = rows[1:]
    if any(len(r) != len(header) for r in body): raise ValueError('ragged CSV')
    keys = [r[0].strip() for r in body]
    if any(not k for k in keys) or len(set(keys)) != len(keys): raise ValueError('blank/duplicate row key')
    return header, body, keys


def compare_file(reference, actual):
    if reference.is_symlink() or actual.is_symlink():
        raise ValueError('symlink is not a regular result file')
    if not reference.is_file() or not actual.is_file():
        raise ValueError('missing regular file: R=%s Java=%s' % (reference.is_file(), actual.is_file()))
    rr, jj = reference.read_bytes(), actual.read_bytes()
    rh, r, rk = table(rr); jh, j, jk = table(jj)
    if rh != jh: raise ValueError('column names/order differ: %r != %r' % (rh, jh))
    if rk != jk: raise ValueError('row keys/order differ')
    stats = {col: {'n': 0, 'same': 0, 'different': 0} for col in rh}
    samples = []
    for i, (rv, jv) in enumerate(zip(r, j)):
        for k, col in enumerate(rh):
            a, b = (rv[k].strip(), jv[k].strip()) if col in TEXT_COLUMNS else (numeric_token(rv[k]), numeric_token(jv[k]))
            stats[col]['n'] += 1
            if a == b:
                stats[col]['same'] += 1
            else:
                stats[col]['different'] += 1
                if len(samples) < 12:
                    samples.append({'row': rk[i], 'column': col, 'R': rv[k].strip(), 'Java': jv[k].strip(),
                                    'R_token': a, 'Java_token': b})
    return {'rows': len(r), 'columns': stats, 'samples': samples, 'bytes_equal': rr == jj,
            'reference_sha256': hashlib.sha256(rr).hexdigest(), 'java_sha256': hashlib.sha256(jj).hexdigest()}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root', type=pathlib.Path, default=pathlib.Path(__file__).resolve().parent.parent)
    ap.add_argument('--java-root', type=pathlib.Path, required=True)
    ap.add_argument('--level', choices=('numeric', 'bytes'), default='bytes')
    ap.add_argument('--report', type=pathlib.Path)
    a = ap.parse_args(argv)
    corpus = a.root / 'verify/corpus'
    discovered = {p.name for p in corpus.iterdir() if (p/'counts.csv').is_file()}
    summary = {'scope': '30-case numeric corpus; not complete feature/PDF release contract',
               'level': a.level, 'files': {}, 'structural_errors': [], 'columns': {}}
    if discovered != set(CASES):
        summary['structural_errors'].append('case manifest mismatch: missing=%s unexpected=%s' %
                                            (sorted(set(CASES)-discovered), sorted(discovered-set(CASES))))
    different, bytes_different = 0, 0
    for case in CASES:
        for side, directory in (('R', corpus/case/'ref'), ('Java', a.java_root/case)):
            if not directory.is_dir() or directory.is_symlink():
                summary['structural_errors'].append(f'{case}: missing real {side} directory')
                continue
            actual = {p.name for p in directory.iterdir()}
            expected = set(expected_files(case))
            if actual != expected:
                summary['structural_errors'].append(
                    f'{case} {side} inventory: missing={sorted(expected-actual)}, unexpected={sorted(actual-expected)}')
        for name in expected_files(case):
            key = case + '/' + name
            try:
                r = compare_file(corpus/case/'ref'/name, a.java_root/case/name)
                summary['files'][key] = r
                bytes_different += not r['bytes_equal']
                for col, stat in r['columns'].items():
                    # Keep LRT metrics separate from the Wald columns.
                    label = 'LRT.' + col if case == 'apple_factorial' else col
                    total = summary['columns'].setdefault(label, {'n':0, 'same':0, 'different':0})
                    for field in total: total[field] += stat[field]
                    different += stat['different']
            except (ValueError, OSError, UnicodeError, csv.Error) as exc:
                summary['structural_errors'].append(key + ': ' + str(exc))
    summary.update(numeric_differences=different, byte_different_files=bytes_different,
                   files_checked=len(summary['files']))
    failed = bool(summary['structural_errors'] or different or
                  (a.level == 'bytes' and bytes_different))
    summary['passed'] = not failed
    if a.report:
        a.report.parent.mkdir(parents=True, exist_ok=True)
        a.report.write_text(json.dumps(summary, indent=2, ensure_ascii=False)+'\n', encoding='utf-8')
    for col, s in summary['columns'].items():
        print('%-20s n=%-8d same=%-8d different=%-8d exact=%.6f%%' %
              (col, s['n'], s['same'], s['different'], 100*s['same']/s['n']))
    for error in summary['structural_errors']: print('STRUCTURAL_ERROR', error)
    print('STRICT %s files=%d structural=%d numeric_differences=%d byte_different_files=%d' %
          ('PASS' if not failed else 'FAIL', summary['files_checked'], len(summary['structural_errors']), different, bytes_different))
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
