#!/usr/bin/env python3
"""Live R vs single-comparison apple107 exports, including ES01 shrink observations."""
import argparse
from collections import Counter
import csv
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import struct
import subprocess
import sys
import time

VERIFY = Path(__file__).resolve().parent
# Load by path so this also works with python3 -IB, without adding cwd to sys.path.
spec = importlib.util.spec_from_file_location('extended', VERIFY/'check_extended_features.py')
ext = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ext)

COMP = 'KID_vs_BLO'
CASE = 'verify/corpus/apple107'
PLOTS = {'plotMA': ('baseMean', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj', 'significant(alpha=0.1)'),
         'plotDispEsts': ('baseMean', 'dispGeneEst', 'dispFit', 'dispMAP', 'dispOutlier')}
DIAGNOSTICS = ('statShrink', 'pvalueShrink')
FEATURES = {**ext.FEATURES, **{name: ('matrix', name) for name in PLOTS}}
CORE = ('results', 'dispersions', 'size_factors')
NUMBER = re.compile(r' *[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?')


def read_csv(path):
    with ext.regular(path).open(encoding='utf-8', newline='') as stream:
        return list(csv.reader(stream, strict=True))


def input_keys(counts, sample_info):
    data, info = read_csv(counts), read_csv(sample_info)
    if not data or len(data) < 2 or len(data[0]) != 7 or data[0][0] != 'gene_id':
        raise ValueError('expected a six-sample count matrix')
    samples = data[0][1:]
    groups = ['BLO'] * 3 + ['KID'] * 3
    if (not all(samples) or len(set(samples)) != 6 or
            info != [['sample', 'group']] + [[s, g] for s, g in zip(samples, groups)]):
        raise ValueError('expected BLO controls first, then KID, in count-column order')
    if (sample_info.parent/'annotation.csv').exists():
        raise ValueError('annotation.csv would trigger the factorial Java workflow')
    if any(len(r) != 7 or not r[0] or not all(x.isdecimal() for x in r[1:]) for r in data[1:]):
        raise ValueError('invalid count row')
    genes = [r[0] for r in data[1:]]
    if len(set(genes)) != len(genes):
        raise ValueError('duplicate genes')
    zeros = Counter(r[1:].count('0') for r in data[1:])
    return genes, samples, dict(sorted(zeros.items()))


def categories(word, token, logical):
    """Keep NA and NaN distinct. Finite values, including signed zero, must round-trip exactly."""
    r = struct.unpack('>d', word)[0]
    if word in ext.R_NA:
        expected = 'NA'
    elif logical:
        if r not in (0.0, 1.0):
            raise ValueError('invalid R logical payload ' + word.hex())
        expected = 'true' if r else 'false'
    elif not math.isfinite(r):
        expected = 'NaN' if math.isnan(r) else ('Inf' if r > 0 else '-Inf')
    else:
        expected = 'finite'
    if token in ('NA', 'NaN', 'Inf', '-Inf') or (logical and token in ('true', 'false')):
        return expected, token, None
    if not logical and NUMBER.fullmatch(token):
        value = float(token)
        if math.isfinite(value):
            return expected, 'finite', struct.pack('>d', value)
    return expected, 'invalid', None


def compare_csv(ref, path, feature, genes, samples):
    error = ref.with_suffix('.error')
    if error.exists():
        raise ValueError(ext.regular(error).read_text(encoding='utf-8').strip())
    columns = DIAGNOSTICS if feature == 'normalDiagnostics' else PLOTS.get(feature, samples)
    keys, fields, raw = ext.read_reference(ref, feature, genes, columns)
    data = read_csv(path)
    header = ['sample' if feature == 'poscounts' else 'gene', *fields]
    if feature in ('normal', 'normalDiagnostics'):
        header = ['gene', *ext.SHRINK_FIELDS, *DIAGNOSTICS]
    if not data or data[0] != header or any(len(r) != len(header) for r in data[1:]):
        raise ValueError('wrong Java schema: ' + str(path))
    if [r[0] for r in data[1:]] != keys:
        raise ValueError('wrong Java row set or order: ' + str(path))
    indices = [header.index(field) for field in fields]
    different, kinds = Counter(), Counter()
    reference = {field: Counter() for field in fields}
    actual = {field: Counter() for field in fields}
    first, examples, max_abs = None, {}, 0.0
    for i, row in enumerate(data[1:]):
        for j, field in enumerate(fields):
            offset = 8 * (i * len(fields) + j)
            word = raw[offset:offset+8]
            text = row[indices[j]]
            logical = feature in PLOTS and j == len(fields)-1
            r, java, parsed = categories(word, text, logical)
            reference[field][r] += 1
            actual[field][java] += 1
            if r == java and (r != 'finite' or parsed == word):
                continue
            kind = r + '->' + java
            different[field] += 1
            kinds[kind] += 1
            if r == java == 'finite':
                delta = abs(struct.unpack('>d', word)[0] - struct.unpack('>d', parsed)[0])
                max_abs = max(max_abs, delta)
            if kind not in examples:
                examples[kind] = {'row_number': i+1, 'row': keys[i], 'column': field, 'kind': kind,
                                  'R': word.hex(), 'Java': parsed.hex() if parsed else text, 'Java_text': text}
                if first is None:
                    first = examples[kind]
    return {'passed': not different, 'rows': len(keys), 'values': len(raw)//8,
            'different': sum(different.values()), 'by_column': dict(different), 'by_kind': dict(kinds),
            'first': first, 'first_by_kind': examples, 'max_abs_finite': max_abs if math.isfinite(max_abs) else 'Inf',
            'reference_categories': reference, 'java_categories': actual,
            'java_sha256': ext.digest(path), 'r_payload_sha256': hashlib.sha256(raw).hexdigest()}


def names(suffixes):
    return {f'{COMP}_{s}.csv' for s in suffixes}


def check_observer(out, method):
    direct, observed = out/method, out/(method+'-observed')
    files = names((*CORE, 'shrink'))
    for directory in (direct, observed):
        ext.inventory(directory, files)
    ext.inventory(out/(method+'-bits'), {COMP+'.bits'})
    hashes = {f: {'direct': ext.digest(direct/f), 'observed': ext.digest(observed/f)} for f in sorted(files)}
    changed = [f for f in hashes if hashes[f]['direct'] != hashes[f]['observed']]
    return {'passed': not changed, 'changed': changed, 'files': hashes}


def check_feature(out, feature, genes, samples):
    directory, suffix = FEATURES[feature]
    ref = out/'R'/f'{COMP}-{feature}'
    path = out/directory/f'{COMP}_{suffix}.csv'
    result = ext.checked(compare_csv, ref, path, feature, genes, samples)
    if feature in ext.SHRINK:
        raw = ext.checked(ext.compare_bits, ref, out/(feature+'-bits')/(COMP+'.bits'), feature, COMP, genes)
        observer = ext.checked(check_observer, out, feature)
        result.update(csv_passed=result['passed'], raw_bits=raw, observer=observer,
                      passed=result['passed'] and raw['passed'] and observer['passed'])
    if feature == 'normal':
        diag = ext.checked(compare_csv, out/'R'/f'{COMP}-normalDiagnostics', path, 'normalDiagnostics', genes, samples)
        result.update(lfc_se_passed=result['passed'], diagnostics=diag, passed=result['passed'] and diag['passed'])
    return result


def check_inventory(out):
    ext.inventory(out/'R', {f'{COMP}-{name}.{suffix}' for name in (*FEATURES, 'normalDiagnostics')
                            for suffix in ('bits', 'rows', 'cols')})
    ext.inventory(out/'matrix', names((*CORE, *(s for d, s in FEATURES.values() if d == 'matrix'))))
    ext.inventory(out/'poscounts', names(CORE))
    return {'passed': True}


def commands(jar, counts, info, out, oracle, checker):
    classes = out/'checker'
    classes.mkdir()
    (out/'R').mkdir()
    yield 'R', ['Rscript', '--vanilla', str(oracle), str(counts), str(info), str(out/'R')]
    yield 'compile', ['javac', '-J-XX:ActiveProcessorCount=1', '--release', '11', '-proc:none', '-implicit:none',
                      '-encoding', 'UTF-8', '-cp', str(jar), '-d', str(classes), str(checker)]
    options = {'matrix': ['-Ddeseq2.vst=1', '-Ddeseq2.rlog=1', '-Ddeseq2.norm=1', '-Ddeseq2.plots=1'],
               'poscounts': ['-Ddeseq2.sizeFactors=poscounts'],
               **{name: ['-Ddeseq2.shrink='+name] for name in ext.SHRINK}}
    for name, params in options.items():
        jvm = ['java', '-XX:ActiveProcessorCount=1', '-XX:+UseSerialGC', '-Xmx4g',
               '-Ddeseq2.csv.profile=quoted', *params, '-cp']
        yield name, [*jvm, str(jar), 'org.deseq2.DESeqAnalysis', str(counts), str(out/name), str(info)]
        if name in ext.SHRINK:
            bits = out/(name+'-bits')
            bits.mkdir()
            observed = name+'-observed'
            yield observed, [*jvm, str(jar)+os.pathsep+str(classes), 'org.deseq2.AppleShrinkBits',
                             str(counts), str(out/observed), str(info), str(bits)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--jar-sha256', required=True)
    parser.add_argument('--data-root', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True, help='new directory; never overwrite a previous run')
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    counts, info = (args.data_root.resolve(strict=True)/CASE/name for name in ('counts.csv', 'sample_info.csv'))
    oracle, checker = VERIFY/'oracle/apple_features.R', VERIFY/'oracle/AppleShrinkBits.java'
    lock = VERIFY/'config/strict-corpus-lock.json'
    paths = (jar, counts, info, lock, oracle, checker, Path(__file__).resolve(), Path(ext.__file__))
    initial = {str(p): ext.digest(ext.regular(p)) for p in paths}
    if initial[str(jar)] != args.jar_sha256:
        raise ValueError('wrong candidate JAR SHA-256')
    frozen = json.loads(lock.read_bytes())['files']
    for p in (counts, info):
        if initial[str(p)] != frozen[f'{CASE}/{p.name}']:
            raise ValueError('input does not match frozen corpus: ' + str(p))
    genes, samples, zeros = input_keys(counts, info)
    out = args.out.absolute()
    if os.pathsep in str(jar) or os.pathsep in str(out):
        raise ValueError('JAR and checker paths cannot contain a Java classpath separator')
    out.mkdir()
    env = dict(os.environ, TZ='UTC', LC_ALL='C.UTF-8', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    for key in ('JAVA_TOOL_OPTIONS', 'JDK_JAVA_OPTIONS', 'JDK_JAVAC_OPTIONS', '_JAVA_OPTIONS', 'CLASSPATH', 'LD_PRELOAD'):
        env.pop(key, None)
    stages = []
    for name, cmd in commands(jar, counts, info, out, oracle, checker):
        if ext.digest(jar) != args.jar_sha256:
            raise ValueError('candidate JAR changed before ' + name)
        start = time.monotonic()
        stage = {'name': name, 'command': cmd, 'log': name+'.log'}
        with (out/stage['log']).open('xb') as log:
            try:
                stage['exit_code'] = subprocess.run(cmd, cwd=out, env=env, stdout=log, stderr=subprocess.STDOUT,
                                                    timeout=900).returncode
            except (OSError, subprocess.TimeoutExpired) as exc:
                stage.update(exit_code=None, error=str(exc))
        stage['seconds'] = round(time.monotonic()-start, 3)
        stage['log_sha256'] = ext.digest(out/stage['log'])
        stages.append(stage)
        print('STAGE', name, 'exit', stage['exit_code'], 'seconds', stage['seconds'], flush=True)
    results = {name: check_feature(out, name, genes, samples) for name in FEATURES}
    for name, result in results.items():
        print('APPLE', name, 'PASS' if result['passed'] else 'FAIL', 'values', result.get('values'),
              'different', result.get('different'), 'first', result.get('first') or result.get('error'))
        for channel in ('raw_bits', 'observer', 'diagnostics'):
            if channel in result:
                row = result[channel]
                print(' ', channel, 'PASS' if row['passed'] else 'FAIL', row.get('different'), row.get('first') or row.get('error'))
    inventory = ext.checked(check_inventory, out)
    unchanged = all(p.is_file() and ext.digest(p) == initial[str(p)] for p in paths)
    passed = (unchanged and inventory['passed'] and all(s['exit_code'] == 0 for s in stages)
              and all(r['passed'] for r in results.values()))
    report = {'case': 'apple107', 'comparison': COMP, 'samples': samples, 'genes': len(genes),
              'rows_by_zero_count': zeros, 'jar_sha256': initial[str(jar)], 'inputs': initial,
              'scope': 'R binary64 vs CSV (finite bits, distinct NA/NaN, exact logicals); ES01 LFC/SE; '
                       'normal diagnostics vs R prior-refit Wald columns; full plot data, not graphics',
              'cpu_affinity': sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else None,
              'unchanged': unchanged, 'stages': stages, 'inventory': inventory, 'results': results, 'passed': passed}
    with (out/'apple_features.json').open('x', encoding='utf-8') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write('\n')
    return 0 if passed else 1


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, OSError, csv.Error, subprocess.SubprocessError) as exc:
        sys.exit('APPLE FEATURE FAIL: ' + str(exc))
