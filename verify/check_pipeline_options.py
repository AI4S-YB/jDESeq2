#!/usr/bin/env python3
"""End-to-end gate for the size-factor, vst and rlog command-line options.

R 4.1.2 with DESeq2 1.34.0 runs every setting of verify/oracle/pipeline_options.R
on a locked corpus case and stores its numeric vectors as raw doubles. The
Java corpus CLI is then run once per setting and every CSV cell it writes is
compared as a binary64 word. A setting that R refuses must be refused by the
port with the same message, after the outputs of the comparisons R completed
match.
"""
import argparse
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
COMPARISONS = ('J15_vs_J21', 'T15_vs_T21', 'J15_vs_T15', 'J21_vs_T21')
R_NA_LOW = 0x7a2


def is_nan(wanted):
    word = struct.unpack('>Q', wanted)[0]
    return word >> 52 == 0x7ff and word & 0xfffffffffffff


def is_r_na(wanted):
    """R_IsNA: a NaN whose low word is 1954, whatever the quiet bit."""
    word = struct.unpack('>Q', wanted)[0]
    return is_nan(wanted) and word & 0xffffffff == R_NA_LOW
SIZE_FACTORS = {'iterate': ['-Ddeseq2.sizeFactors=iterate'], 'mean': ['-Ddeseq2.locfunc=mean'],
                'geo': ['-Ddeseq2.geoMeans={ref}/geoMeans.txt'],
                'ctrl': ['-Ddeseq2.controlGenes={ref}/controlGenes.txt']}
TRANSFORMS = {'vst_fast': ('vst', ['-Ddeseq2.vst=fast']),
              'vst_nsub': ('vst', ['-Ddeseq2.vst=fast', '-Ddeseq2.vst.nsub=200']),
              'vst_unblind': ('vst', ['-Ddeseq2.vst=fast', '-Ddeseq2.vst.blind=false']),
              'rlog_reuse': ('rlog', ['-Ddeseq2.rlog=false']),
              'rlog_frozen': ('rlog', ['-Ddeseq2.rlog=false', '-Ddeseq2.rlog.intercept={ref}/rlogIntercept.txt']),
              'rlog_prior': ('rlog', ['-Ddeseq2.rlog=false', '-Ddeseq2.rlog.betaPriorVar=0.25'])}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def squash(text):
    return ' '.join(text.split())


def core_message(message):
    # S4 wrappers add "error in evaluating the argument ... for function 'assay': "
    return squash(message.split("'assay': ")[-1])


def read_reference(ref):
    keys = ref.with_suffix('.rows').read_text(encoding='utf-8').splitlines()
    fields = ref.with_suffix('.cols').read_text(encoding='utf-8').splitlines()
    raw = ref.with_suffix('.bits').read_bytes()
    if not keys or not fields or len(raw) != len(keys) * len(fields) * 8:
        raise ValueError('bad reference payload: ' + str(ref))
    return keys, fields, raw


def cell(token, wanted):
    """The Java CSV token against the R word; None when they agree.
    R's format prints NA for R's NA (R_IsNA: NaN with low word 1954, either
    payload) and NaN for every other NaN."""
    if token == 'NA':
        return None if is_r_na(wanted) else 'NA'
    if token == 'NaN':
        return None if is_nan(wanted) and not is_r_na(wanted) else 'NaN'
    if token in ('Inf', '-Inf'):
        expected = math.inf if token == 'Inf' else -math.inf
        return None if struct.unpack('>d', wanted)[0] == expected else token
    if token == 'TRUE' or token == 'FALSE':
        expected = 1.0 if token == 'TRUE' else 0.0
        return None if struct.unpack('>d', wanted)[0] == expected else token
    try:
        value = float(token)
    except ValueError:
        return token
    if struct.pack('>d', value) == wanted:
        return None
    return token


def compare(ref, csv_path, first_column):
    """Raw-bit comparison of one Java CSV against one R reference."""
    keys, fields, raw = read_reference(ref)
    with csv_path.open(encoding='utf-8', newline='') as stream:
        data = list(csv.reader(stream, strict=True))
    if not data or data[0] != [first_column, *fields] or any(len(row) != len(fields) + 1 for row in data[1:]):
        raise ValueError('wrong Java schema: ' + str(csv_path))
    if [row[0] for row in data[1:]] != keys:
        raise ValueError('wrong Java row set or order: ' + str(csv_path))
    bad, first = 0, None
    for i, row in enumerate(data[1:]):
        for j, token in enumerate(row[1:]):
            offset = 8 * (i * len(fields) + j)
            wanted = raw[offset:offset + 8]
            actual = cell(token.strip(), wanted)
            if actual is not None:
                bad += 1
                if first is None:
                    first = {'row': keys[i], 'column': fields[j], 'R': wanted.hex(), 'Java': actual}
    return {'rows': len(keys), 'columns': len(fields), 'values': len(raw) // 8, 'different': bad,
            'first': first, 'passed': bad == 0, 'java_sha256': sha(csv_path),
            'r_payload_sha256': hashlib.sha256(raw).hexdigest()}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jar', type=Path, required=True)
    ap.add_argument('--case', required=True,
                    choices=('constant_expr', 'high_count', 'mid_scale', 'sparse_peaks', 'tiny_rand'))
    ap.add_argument('--data-root', type=Path, default=ROOT)
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    jar = args.jar.resolve(strict=True)
    relative = f'verify/corpus/{args.case}/counts.csv'
    counts = (args.data_root/relative).resolve(strict=True)
    oracle = ROOT/'verify/oracle/pipeline_options.R'
    lock = ROOT/'verify/config/strict-corpus-lock.json'
    initial = {str(path): digest for path, digest in ((jar, sha(jar)), (counts, sha(counts)),
                                                       (oracle, sha(oracle)), (lock, sha(lock)),
                                                       (Path(__file__).resolve(), sha(Path(__file__).resolve())))}
    if initial[str(counts)] != json.loads(lock.read_bytes())['files'][relative]:
        raise ValueError('input does not match the frozen corpus')
    out = args.out.absolute()
    if os.pathsep in str(jar) or os.pathsep in str(out):
        raise ValueError('JAR and checker paths cannot contain a Java classpath separator')
    out.mkdir()
    reference = out/'ref'
    reference.mkdir()
    env = dict(os.environ, TZ='UTC', LC_ALL='C.UTF-8', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               R_LIBS_USER=os.path.expanduser('~/Rlibs'))
    for key in ('JAVA_TOOL_OPTIONS', 'JDK_JAVA_OPTIONS', 'JDK_JAVAC_OPTIONS', '_JAVA_OPTIONS',
                'CLASSPATH', 'LD_PRELOAD'):
        env.pop(key, None)
    stages, failures = [], []

    def run(name, cmd):
        if sha(jar) != initial[str(jar)]:
            raise ValueError('candidate JAR changed before ' + name)
        with (out/(name+'.log')).open('xb') as log:
            rc = subprocess.run(cmd, cwd=out, env=env, stdout=log, stderr=subprocess.STDOUT, timeout=3600).returncode
        stages.append({'name': name, 'command': cmd, 'exit_code': rc})
        return rc

    if run('oracle', ['Rscript', '--vanilla', str(oracle), str(counts), str(reference)]):
        raise ValueError('reference run failed: ' + str(out/'oracle.log'))
    if 'PIPELINE OPTIONS REFERENCE COMPLETE' not in (out/'oracle.log').read_text(encoding='utf-8', errors='replace'):
        raise ValueError('incomplete reference run')

    results = {}
    for setting, options in {**SIZE_FACTORS, **{k: v[1] for k, v in TRANSFORMS.items()}}.items():
        dest = out/setting
        cmd = ['java', '-Xmx4g', *[o.format(ref=reference) for o in options], '-cp', str(jar),
               'org.deseq2.DESeqAnalysis', str(counts), str(dest)]
        rc = run(setting, cmd)
        errors = {name: core_message((reference/f'{name}-{setting}.error').read_text(encoding='utf-8'))
                  for name in COMPARISONS if (reference/f'{name}-{setting}.error').is_file()}
        log = (out/(setting+'.log')).read_text(encoding='utf-8', errors='replace')
        tables, unreached, passed, stopped = {}, [], True, False
        for name in COMPARISONS:
            # the Java run handles the comparisons in this order and stops at
            # the first refusal, so later comparisons are not reached in it
            if stopped:
                unreached.append(name)
                continue
            if name in errors:
                stopped = True
                if errors[name] not in squash(log):
                    failures.append(f'{setting}/{name}: R refused with "{errors[name]}", Java did not')
                continue
            leaves = (('size_factors.csv', 'sample', 'sizeFactors'), ('dispersions.csv', 'gene', 'dispersions'),
                      ('results.csv', 'gene', 'results')) if setting in SIZE_FACTORS else (
                      (TRANSFORMS[setting][0] + '.csv', 'gene', ''),)
            for leaf, column, part in leaves:
                path = dest/f'{name}_{leaf}'
                ref = reference/(f'{name}-{setting}' + ('-' + part if part else ''))
                if not path.is_file():
                    failures.append(f'{setting}/{name}: missing {leaf}')
                    continue
                outcome = compare(ref, path, column)
                tables[f'{name}:{part or "matrix"}'] = outcome
                passed &= outcome['passed']
        if not errors and rc:
            failures.append(f'{setting}: Java exited {rc} where R succeeded')
        if errors and rc == 0:
            failures.append(f'{setting}: Java succeeded where R refused')
        results[setting] = {'options': options, 'exit_code': rc, 'r_refused': errors, 'tables': tables,
                            'unreached_after_refusal': unreached,
                            'passed': passed and all(t['passed'] for t in tables.values())}
    unchanged = all(sha(Path(p)) == digest for p, digest in initial.items())
    passed = unchanged and not failures and all(r['passed'] for r in results.values())
    report = {'scope': 'R raw doubles vs Java CSV for the size-factor, vst and rlog command-line options',
              'case': args.case, 'jar_sha256': initial[str(jar)], 'inputs': initial, 'unchanged': unchanged,
              'stages': stages, 'results': results, 'failures': failures, 'passed': passed}
    (out/'pipeline_options.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    values = sum(t['values'] for r in results.values() for t in r['tables'].values())
    different = sum(t['different'] for r in results.values() for t in r['tables'].values())
    refused = sum(len(r['r_refused']) for r in results.values())
    print(f'PIPELINE OPTIONS case={args.case} settings={len(results)} values={values} different={different}'
          f' r_refused={refused} ' + ('PASS' if passed else 'FAIL'))
    return 0 if passed else 1


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, OSError, csv.Error, subprocess.SubprocessError) as exc:
        sys.exit('PIPELINE OPTIONS FAIL: ' + str(exc))
