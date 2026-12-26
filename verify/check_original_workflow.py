#!/usr/bin/env python3
"""Compare the original three-file workflow on Linux/WSL, including raw PDF bytes.

This is not the 30-case DESeqAnalysis gate. It runs demodata/DiffAnalysis.r
itself, with the required packages checked in-process before sourcing it
(so that the script does not invoke its dependency installers). The files
are compared unmodified, including all tables and MA PDFs.
"""
import argparse
import collections
import csv
import datetime
import hashlib
import io
import json
import os
from pathlib import Path
import struct
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
TABLE_COLUMNS = ['gene', 'baseMean', 'log2FoldChange', 'lfcSE', 'pvalue', 'padj']


def table(raw):
    rows = list(csv.reader(io.StringIO(raw.decode('utf-8')), delimiter='\t', quoting=csv.QUOTE_NONE))
    if not rows or rows[0] != TABLE_COLUMNS or any(len(row) != len(TABLE_COLUMNS) for row in rows[1:]):
        raise ValueError('invalid workflow table schema')
    return rows[1:]


def table_diff(ref, actual):
    r, j = table(ref), table(actual)
    rk, jk = [row[0] for row in r], [row[0] for row in j]
    if rk != jk:
        return {'reference_rows': len(r), 'java_rows': len(j), 'row_order_or_selection_differ': True,
                'only_in_reference': sorted(set(rk)-set(jk))[:8], 'only_in_java': sorted(set(jk)-set(rk))[:8]}
    differences, first = collections.Counter(), None
    for rrow, jrow in zip(r, j):
        for field, a, b in zip(TABLE_COLUMNS[1:], rrow[1:], jrow[1:]):
            if a != b:
                differences[field] += 1
                if first is None:
                    first = {'gene': rrow[0], 'column': field, 'R': a, 'Java': b}
    return {'rows': len(r), 'different_text_fields': dict(differences), 'first_difference': first}


def compare_files(rdir, jdir, expected):
    report = {}
    for name in sorted(expected):
        r, j = rdir / name, jdir / name
        if not r.is_file() or not j.is_file():
            report[name] = {'passed': False, 'reference_present': r.is_file(), 'java_present': j.is_file()}
            continue
        a, b = r.read_bytes(), j.read_bytes()
        entry = {'passed': a == b, 'reference_sha256': hashlib.sha256(a).hexdigest(),
                 'java_sha256': hashlib.sha256(b).hexdigest()}
        if name.endswith('.xls'):
            try:
                entry.update(table_diff(a, b))
                if name.endswith('_results.all.xls') and not entry.get('rows'):
                    entry.update(passed=False, diagnostic='empty or structurally different full result tables')
            except (ValueError, UnicodeError, csv.Error) as exc:
                entry.update(passed=False, diagnostic=str(exc))
        elif not all(pdf.startswith(b'%PDF-') and pdf.rstrip().endswith(b'%%EOF') for pdf in (a, b)):
            entry.update(passed=False, diagnostic='missing PDF header or EOF')
        report[name] = entry
    unexpected = {'R': sorted({p.name for p in rdir.iterdir()} - expected),
                  'Java': sorted({p.name for p in jdir.iterdir()} - expected)}
    return report, unexpected


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pdf_clock(path, expected_date):
    raw = path.read_bytes()
    for field in (b'CreationDate', b'ModDate'):
        if raw.count(b'/' + field + b' (D:' + expected_date + b')') != 1:
            raise ValueError(f'R PDF did not use the pinned {field.decode()}: {path}')


def read_bits(path, keys):
    data = path.read_bytes()
    if len(data) < 8 or data[:4] != b'DA01' or struct.unpack_from('>I', data, 4)[0] != len(keys):
        raise ValueError(f'Invalid workflow bit header or row count: {path}')
    pos = 8
    for key in keys:
        if pos + 4 > len(data):
            raise ValueError(f'Truncated workflow bit keys: {path}')
        size = struct.unpack_from('>I', data, pos)[0]
        pos += 4
        if not size or data[pos:pos + size] != key.encode('utf-8'):
            raise ValueError(f'Workflow bit key/order mismatch at {key!r}: {path}')
        pos += size
    if len(data) != pos + 8 * len(keys) * (len(TABLE_COLUMNS) - 1):
        raise ValueError(f'Truncated or trailing workflow bit payload: {path}')
    return data[pos:]


def compare_bits(rpath, jpath, rows):
    keys = [row[0] for row in rows]
    if len(set(keys)) != len(keys) or any(not key for key in keys):
        raise ValueError('Invalid or duplicate workflow row keys')
    ref = read_bits(rpath, keys)
    actual = read_bits(jpath, keys)
    first = None
    differences = collections.Counter()
    missing = collections.Counter()
    for i, (r, j) in enumerate(zip(struct.iter_unpack('>Q', ref), struct.iter_unpack('>Q', actual))):
        col, row = divmod(i, len(keys))
        name = TABLE_COLUMNS[col + 1]
        if r[0] == 0x7ff00000000007a2:
            missing[name] += 1
        if r != j:
            differences[name] += 1
            if first is None:
                first = {'gene': keys[row], 'column': name, 'R': f'{r[0]:016x}', 'Java': f'{j[0]:016x}'}
    return {'passed': ref == actual, 'rows': len(keys), 'values': len(ref) // 8,
            'reference_sha256': digest(rpath), 'java_sha256': digest(jpath),
            'reference_na': dict(missing), 'different_bits': dict(differences), 'first_difference': first}


def run_bit_gate(out, expected, jar, argv, jvm, env, r_env, stages):
    # Both observed runs must reproduce the regular CLI exports too. A
    # correctly behaving probe is not a substitute for a real java -jar run.
    root = out / 'bits'
    root.mkdir()
    classes = root / 'checker'
    classes.mkdir()
    checker = ROOT / 'verify/oracle/OriginalWorkflowBits.java'
    driver = ROOT / 'verify/oracle/original_workflow_bits.R'
    subprocess.run(['javac', '--release', '11', '-encoding', 'UTF-8', '-cp', str(jar),
                    '-d', str(classes), str(checker)], cwd=root, env=env, check=True)
    unchanged = True
    bit_files = {name + '.bits' for name in expected if name.endswith('.xls')}
    for side in ('R', 'Java'):
        directory = root / side
        data = root / (side + '-raw')
        directory.mkdir()
        data.mkdir()
        if side == 'R':
            cmd = ['Rscript', '--vanilla', str(driver), *argv]
            process_env = dict(r_env, DESEQ2_ORIGINAL_BITS=str(data))
        else:
            cmd = [*jvm, '-cp', str(jar) + os.pathsep + str(classes),
                   'org.deseq2.OriginalWorkflowBits', *argv, str(data)]
            process_env = env
        with (root / (side + '.log')).open('xb') as stream:
            rc = subprocess.run(cmd, cwd=directory, env=process_env,
                                stdout=stream, stderr=subprocess.STDOUT).returncode
        stages.append({'stage': side + '-bits', 'argv': cmd, 'exit_code': rc})
        if rc != 0:
            raise ValueError(f'Workflow bit probe {side} exited {rc}: {root}/{side}.log')
        if {p.name for p in data.iterdir()} != bit_files:
            raise ValueError(f'Unexpected bit-file inventory for {side}')
        if {p.name for p in directory.iterdir()} != expected:
            raise ValueError(f'Unexpected output inventory for observed {side} run')
        for name in expected:
            if digest(directory / name) != digest(out / side / name):
                unchanged = False
                print('OBSERVER OUTPUT CHANGED', side, name, file=sys.stderr)
    results = {}
    for name in sorted(expected):
        if name.endswith('.xls'):
            rows = table((out / 'R' / name).read_bytes())
            if name.endswith('_results.all.xls') and not rows:
                raise ValueError('Empty full table in bit gate: ' + name)
            results[name] = compare_bits(root / 'R-raw' / (name + '.bits'),
                                         root / 'Java-raw' / (name + '.bits'), rows)
    values = sum(r['values'] for r in results.values())
    mismatch = sum(sum(r['different_bits'].values()) for r in results.values())
    ok = unchanged and values > 0 and mismatch == 0 and all(r['passed'] for r in results.values())
    print('WORKFLOW BITS %s values=%d mismatches=%d observer_outputs_identical=%s' %
          ('PASS' if ok else 'FAIL', values, mismatch, unchanged))
    return {'passed': ok, 'observer_outputs_identical': unchanged, 'values': values,
            'mismatches': mismatch, 'tables': results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', required=True, type=Path)
    parser.add_argument('--counts', required=True, type=Path)
    parser.add_argument('--sample-info', required=True, type=Path)
    parser.add_argument('--comp-info', required=True, type=Path)
    parser.add_argument('--separator', choices=('comma', 'tab'), default='comma')
    parser.add_argument('--ref-at-first', choices=('true', 'false'), required=True)
    parser.add_argument('--pdf-epoch', type=int, default=946684800,
                        help='pin both devices in UTC (default: 2000-01-01), no postprocessing')
    parser.add_argument('--out', required=True, type=Path, help='new output directory')
    args = parser.parse_args()
    if args.pdf_epoch is not None and not 0 <= args.pdf_epoch <= 253402300799:
        parser.error('--pdf-epoch must be Unix seconds in 1970..9999')
    jar, counts, samples, comps = (p.resolve(strict=True) for p in
                                    (args.jar, args.counts, args.sample_info, args.comp_info))
    original = ROOT / 'demodata/DiffAnalysis.r'
    files = {str(p): digest(p) for p in (jar, counts, samples, comps, original, Path(__file__).resolve(),
                                       ROOT / 'verify/oracle/OriginalWorkflowBits.java',
                                       ROOT / 'verify/oracle/original_workflow_bits.R')}
    prefixes = []
    for line in comps.read_text(encoding='utf-8').splitlines():
        if not line.strip():
            continue
        pair = line.split()
        if len(pair) != 2 or pair[0] == pair[1] or any('/' in p or '\\' in p for p in pair):
            raise ValueError('expected two distinct condition names per comp.info row')
        prefixes.append('_vs_'.join(pair))
    if not prefixes or len(set(prefixes)) != len(prefixes):
        raise ValueError('empty comp.info or repeated comparison file name')
    expected = {prefix + suffix for prefix in prefixes
                for suffix in ('_results.all.xls', '_results.padj01.logFC2.xls', '_MAplot.pdf')}
    argv = [str(counts), str(samples), str(comps), 'true' if args.separator == 'comma' else 'false', args.ref_at_first]
    out = args.out.absolute()
    out.mkdir()
    rdir, jdir = out / 'R', out / 'Java'
    rdir.mkdir()
    jdir.mkdir()
    env = dict(os.environ, TZ='UTC', LC_ALL='C.UTF-8', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               DESEQ2_ORIGINAL_R=str(original))
    env.pop('LD_PRELOAD', None)
    r_env = env.copy()
    if args.pdf_epoch is not None:
        clock = ROOT / 'verify/oracle/freeze_r_pdf_clock.c'
        clock_so = out / 'freeze-r-clock.so'
        files[str(clock)] = digest(clock)
        cmd = ['gcc', '-O2', '-fPIC', '-shared', f'-DPDF_TEST_EPOCH={args.pdf_epoch}', str(clock), '-o', str(clock_so)]
        with (out / 'clock-compile.log').open('xb') as stream:
            subprocess.run(cmd, cwd=out, env=env, stdout=stream, stderr=subprocess.STDOUT, check=True)
        files[str(clock_so)] = digest(clock_so)
        r_env['LD_PRELOAD'] = str(clock_so)
    rcmd = ['Rscript', '--vanilla', '-e', '''
stopifnot(getRversion() == "4.1.2", requireNamespace("BiocManager", quietly=TRUE),
          packageVersion("DESeq2") == "1.34.0", packageVersion("apeglm") == "1.16.0",
          packageVersion("RcppNumerical") == "0.7-0", packageVersion("RcppEigen") == "0.3.3.9.1")
source(Sys.getenv("DESEQ2_ORIGINAL_R"))
print(sessionInfo())
''', *argv]
    jvm = ['java', '-Xmx4g', f'-Ddeseq2.pdf.epoch={args.pdf_epoch}']
    jcmd = [*jvm, '-jar', str(jar), *argv]
    stages = []
    for directory, command, process_env in ((rdir, rcmd, r_env), (jdir, jcmd, env)):
        log = out / (directory.name + '.log')
        with log.open('xb') as stream:
            rc = subprocess.run(command, cwd=directory, env=process_env,
                                stdout=stream, stderr=subprocess.STDOUT).returncode
        stages.append({'stage': directory.name, 'argv': command, 'exit_code': rc})
        if rc:
            print(f'{directory.name} exited {rc}: {log}', file=sys.stderr)
    if args.pdf_epoch is not None:
        date = datetime.datetime.fromtimestamp(args.pdf_epoch, datetime.timezone.utc)
        for name in expected:
            if name.endswith('.pdf') and (rdir / name).is_file():
                check_pdf_clock(rdir / name, date.strftime('%Y%m%d%H%M%S').encode('ascii'))
    report, unexpected = compare_files(rdir, jdir, expected)
    bits = {'passed': False, 'error': 'direct reference or Java run failed'}
    if not any(s['exit_code'] for s in stages):
        try:
            bits = run_bit_gate(out, expected, jar, argv, jvm, env, r_env, stages)
        except (OSError, ValueError, subprocess.CalledProcessError) as exc:
            print('WORKFLOW BITS FAIL:', exc, file=sys.stderr)
            bits = {'passed': False, 'error': str(exc)}
    unchanged = all(digest(Path(p)) == sha for p, sha in files.items())
    passed = unchanged and bits['passed'] and not any(s['exit_code'] for s in stages) \
        and not any(unexpected.values()) and all(f['passed'] for f in report.values())
    (out / 'workflow.json').write_text(json.dumps({'passed': passed, 'bits': bits, 'inputs_unchanged': unchanged,
        'inputs': files, 'stages': stages, 'ref_at_first': args.ref_at_first, 'pdf_epoch_utc': args.pdf_epoch,
        'files': report, 'unexpected': unexpected}, indent=2) + '\n', encoding='utf-8')
    for name, entry in report.items():
        print(('PASS ' if entry['passed'] else 'FAIL ') + name)
    print('ORIGINAL WORKFLOW %s files=%d byte_equal=%d' %
          ('PASS' if passed else 'FAIL', len(report), sum(f['passed'] for f in report.values())))
    return 0 if passed else 1


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit(f'ORIGINAL WORKFLOW FAIL: {exc}')
