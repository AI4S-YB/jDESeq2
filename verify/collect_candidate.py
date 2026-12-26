#!/usr/bin/env python3
"""Audit a completed local candidate run and export a compact, non-release receipt.

This collector rejects partial or mixed builds. It expects the directory layout
used by the local Windows + WSL release rehearsal, not an arbitrary CI upload.
It never fabricates a performance or license sign-off. Full runs remain separate
from the compact evidence; no reference data or parsed tables are republished.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import re
from pathlib import Path
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parents[1]


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def junit(directory):
    suites = [ET.parse(p).getroot() for p in directory.glob('TEST-*.xml')]
    totals = {k: sum(int(s.attrib[k]) for s in suites) for k in ('tests', 'errors', 'failures', 'skipped')}
    expected = {'.'.join(p.relative_to(ROOT/'src/test/java').with_suffix('').parts)
                for p in (ROOT/'src/test/java').rglob('*Test.java')
                if not p.name.startswith(('Diagnostic', 'Abstract'))}
    names = {s.attrib['name'] for s in suites}
    require(names == expected and len(suites) == len(expected), f'JUnit suite set changed: {expected ^ names}')
    require(all(len(s.findall('testcase')) == int(s.attrib['tests']) > 0 for s in suites), 'Empty JUnit suite')
    require(not any(totals[k] for k in ('errors', 'failures', 'skipped')) and totals['tests'], str(totals))
    return {'suites': len(suites), **totals}


def core(path, jar_sha, locked):
    manifest = read(path/'manifest.json')
    result = read(path/'strict.json')
    names = {n.removeprefix('verify/corpus/').replace('/ref/', '/') for n in locked if '/ref/' in n}
    require(manifest['inputs'] == locked and manifest['jar_sha256'] == jar_sha, 'Core input or JAR changed')
    require(result['passed'] and result['level'] == 'bytes' and result['files_checked'] == 306
            and set(result['files']) == names and not result['structural_errors']
            and not result['byte_different_files'] and not result['numeric_differences'], 'Core comparison failed')
    statuses = (path/'status.tsv').read_text().splitlines()
    cases = {name.split('/')[0] for name in names}
    require(len(statuses) == len(cases) == 30 and set(statuses) == {s + '\t0' for s in cases}, 'Bad case status')
    require({f.relative_to(path).as_posix() for case in cases for f in (path/case).iterdir()} == names,
            'Actual output inventory changed')
    for name in names:
        case, leaf = name.split('/')
        info = result['files'][name]
        require(info['bytes_equal'] and info['java_sha256'] == info['reference_sha256']
                == locked[f'verify/corpus/{case}/ref/{leaf}'] == sha(path/name), name)
    return {'cases': len(cases), 'files': len(names), 'numeric_differences': 0,
            'byte_different_files': 0, 'java_version': (path/'java-version.log').read_text().splitlines()[0]}


def workflow(path, jar_sha, nfiles, ref_first):
    w = read(path/'workflow.json')
    bits = w['bits']
    require(w['passed'] and w['ref_at_first'] == ref_first and w['inputs_unchanged']
            and not any(w['unexpected'].values()) and bits['observer_outputs_identical']
            and bits['passed'] and not bits['mismatches'], 'Workflow failed: ' + path.name)
    require([(s['stage'], s['exit_code']) for s in w['stages']] ==
            [('R', 0), ('Java', 0), ('R-bits', 0), ('Java-bits', 0)], 'Incomplete workflow stages')
    jcmd = w['stages'][1]['argv']
    require(w['inputs'][jcmd[jcmd.index('-jar') + 1]] == jar_sha, 'Workflow JAR binding mismatch')
    names = set(w['files'])
    tables = {name for name in names if name.endswith('.xls')}
    require(len(names) == nfiles and len(tables) * 3 == nfiles * 2
            and set(bits['tables']) == tables, 'Wrong table/PDF inventory')
    value_count, missing_count = 0, 0
    for side in ('R', 'Java'):
        require({p.name for p in (path/side).iterdir()} == names, 'Workflow output set changed')
        require({p.name for p in (path/'bits'/side).iterdir()} == names, 'Observed workflow output set changed')
    for name, f in w['files'].items():
        require(f['passed'] and sha(path/'R'/name) == sha(path/'Java'/name) == sha(path/'bits/R'/name)
                == sha(path/'bits/Java'/name) == f['reference_sha256'] == f['java_sha256'], name)
        if name in tables:
            raw = bits['tables'][name]
            require(raw['passed'] and not raw['different_bits'] and raw['rows'] == f['rows']
                    and raw['values'] == 5 * f['rows'] and raw['java_sha256'] == raw['reference_sha256']
                    == sha(path/'bits/R-raw'/(name + '.bits')) == sha(path/'bits/Java-raw'/(name + '.bits')),
                    'Invalid or stale raw evidence: ' + name)
            value_count += raw['values']
            missing_count += sum(raw['reference_na'].values())
    require(bits['values'] == value_count > 0, 'Empty or inconsistent bit counts')
    return {'files': len(names), 'raw_values_including_filtered_subsets': value_count, 'raw_differences': 0,
            'na_values': missing_count, 'pdf_epoch_utc': w['pdf_epoch_utc'],
            'full_rows': sum(f['rows'] for n, f in w['files'].items() if n.endswith('_results.all.xls')),
            'filtered_rows': sum(f['rows'] for n, f in w['files'].items() if '_results.padj' in n)}


def benchmark(path, jar_sha, name):
    data = read(path)
    require(data['status'] == 'passed' and data['strict_binding']['jar_sha256'] == jar_sha
            and not data['performance_signoff'] and data['statistics']['pairs'] == 20,
            'Benchmark binding mismatch: ' + name)
    if name == 'original':
        require(data['workflow_binding']['file_count'] == 12 and data['workflow_binding']['raw_values'] == 505395,
                'Missing original raw/byte proof')
    else:
        require(data['workload']['case'] == name, 'Wrong workload in ' + name)
    spec = importlib.util.spec_from_file_location('fair', ROOT/'bench/run_fair_benchmark.py')
    fair = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fair)
    if name == 'original':
        workload = read(path.parents[2]/'original-true/workflow.json')
        frozen = {key: info['reference_sha256'] for key,info in workload['files'].items()}
        require(data['workflow_binding']['reference'] == frozen, 'Original reference changed')
        cpu = data['controls']['cpu']
    else:
        locked = read(ROOT/'verify/config/strict-corpus-lock.json')['files']
        frozen = {leaf:locked[f'verify/corpus/{name}/ref/{leaf}'] for leaf in fair.expected_for_case(name)}
        cpu = data['environment']['affinity'][0]
    require([p['phase'] for p in data['pairs']] == ['warmup'] * 5 + ['measured'] * 20, 'Not a 5+20 run')
    for pos, pair in enumerate(data['pairs']):
        index = pos + 1 if pos < 5 else pos - 4
        require(pair['pair_id'] == f"{pair['phase']}-{index:03d}" and pair['order'] ==
                (['R','Java'] if index % 2 else ['Java','R']), 'Missing or unordered benchmark pair')
        trial = path.parent/pair['pair_id']
        require(read(trial/'pair.json') == pair, 'Pair report drift: ' + pair['pair_id'])
        require(pair['byte_check']['passed'] and pair['admitted'] == (pair['phase'] == 'measured')
                and set(pair['runs']) == {'R', 'Java'}, 'Unverified timing pair')
        for side, run in pair['runs'].items():
            require(run['process_ok'] and run['returncode'] == 0 and run['bytes_verified']
                    and len(run['output_files']) == len(frozen), 'Failed timing subprocess: ' + side)
            timed = run['timed_command']
            require(timed[timed.index('--cpu-list') + 1] == str(cpu) and '--as=8589934592:8589934592' in timed,
                    'Wrong CPU or memory limit')
            require(read(trial/side/'run.json') == run and fair.parse_time(trial/side/'time.txt') == run['metrics'],
                    'Changed process metrics: ' + pair['pair_id'])
            output = trial/side if name == 'original' else trial/side/'output'
            require({k: v['sha256'] for k,v in run['output_files'].items()} == frozen,
                    'Unbound paired output: ' + pair['pair_id'])
            for leaf, digest in frozen.items():
                require(not (output/leaf).is_symlink() and sha(output/leaf) == digest,
                        'Changed timed output: ' + leaf)
    require(fair.summarize(data['pairs'][5:]) == data['statistics'], 'Incorrect paired statistics: ' + name)
    return data['statistics']


def resident_benchmark(path, jar_sha, case, locked):
    spec = importlib.util.spec_from_file_location('warm', ROOT/'bench/run_warm_core.py')
    warm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(warm)
    data = read(path)
    require(data['status'] == 'passed' and not data['performance_signoff']
            and data['strict_binding']['jar_sha256'] == jar_sha and data['workload']['case'] == case
            and data['exits'] == {'R': 0, 'Java': 0} and data['rlimit_as'] == 8192*1024*1024,
            'Wrong resident benchmark scope: ' + case)
    jars = [name for name, digest in data['inputs'].items() if digest == jar_sha]
    cmd = data['commands']['Java']
    require(len(jars) == 1 and cmd[cmd.index('-cp') + 1].startswith(jars[0]+':'), 'Wrong warm JAR')
    require(locked[f'verify/corpus/{case}/counts.csv'] in data['inputs'].values(), 'Wrong preloaded counts')
    for tool in ('run_warm_core.py', 'run_fair_benchmark.py', 'WarmCoreWorker.java', 'warm_core_worker.R'):
        require(sha(ROOT/'bench'/tool) in data['inputs'].values(), 'Warm driver changed: ' + tool)
    for i, pair in enumerate(data['pairs']):
        expected_order = ['R','Java'] if i % 2 == 0 else ['Java','R']
        require(pair['order'] == expected_order, 'Wrong resident run order')
        files = pair['byte_check']['files']
        for side in ('R', 'Java', 'strict_reference'):
            require(set(files[side]) == set(warm.fair.EXPECTED), 'Incorrect resident output set')
            if side != 'strict_reference':
                directory = path.parent/side/str(i)
                require({p.name for p in directory.iterdir()} == set(files[side]), 'Changed warm run inventory')
            for name, record in files[side].items():
                require(record['sha256'] == locked[f'verify/corpus/{case}/ref/{name}'], 'Wrong warm bytes: ' + name)
                if side != 'strict_reference':
                    require(not (directory/name).is_symlink() and sha(directory/name) == record['sha256'],
                            'Changed warm output: ' + name)
    stats = warm.summary(data['pairs'])
    require(stats == data['statistics'], 'Incorrect warm summary')
    return stats


def clean_checkout(base, jar_sha, linux_sha, suites):
    """Two fresh clones of one commit, dependencies downloaded and hash-verified,
    built the same JARs as the rehearsal and passed the same test suite."""
    folder = base/'clean-checkout'
    # Each line of status.txt is "side UTC-time key value".
    rows = [row.split(' ', 3) for row in (folder/'status.txt').read_text(encoding='utf-8').splitlines()]

    def text(side, key):
        hits = [row[3].strip() for row in rows if len(row) == 4 and row[0] == side and row[2] == key]
        require(len(hits) == 1, f'Clean checkout: expected one {side} {key} line')
        return hits[0]

    def junit(side):   # the JUnit lines are written without a time stamp
        hits = [' '.join(row[row.index('junit') + 1:]) for row in rows
                if row[0] == side and 'junit' in row[1:3]]
        require(len(hits) == 1, f'Clean checkout: expected one {side} junit line')
        return {k: int(v) for k, v in (pair.split('=') for pair in hits[0].split())}

    replayed = text('win', 'clone').split()[0]
    require(re.fullmatch(r'[0-9a-f]{40}', replayed) and text('win', 'clone').endswith('dirty=0'),
            'Clean checkout: not a clean clone of one commit')
    require(text('win', 'build+junit') == 'ok', 'Clean checkout: Windows build or tests failed')
    linux_line = next((row for row in rows if row[0] == 'linux' and 'linux-build-ok' in row[-1]), '')
    require(linux_line and 'linux-clone-ok' in linux_line[2] and 'DEPENDENCIES OK' in linux_line[3]
            and 'DEPENDENCIES OK' in text('win', 'deps'),
            'Clean checkout: Linux build, tests or dependency download failed')
    require(text('win', 'jar') == jar_sha == (folder/'win-jar.sha256').read_text().strip(),
            'Clean checkout: the Windows clone built another JAR')
    require(text('linux', 'jar') == linux_sha == (folder/'linux-jar.sha256').read_text().strip(),
            'Clean checkout: the Linux clone built another JAR')
    tests = {side: junit(side) for side in ('win', 'linux')}
    require(all(all(counts[k] == suites['build'][k] for k in counts) for counts in tests.values()),
            'Clean checkout: another test suite ran')
    head = git(['rev-parse', 'HEAD'])
    require(git(['rev-parse', replayed]) == replayed, 'Clean checkout: unknown commit')   # the hash names a commit of this repository
    inputs = ['src', 'build.xml', 'build-pure-java.xml', 'LICENSE', 'NOTICE', 'licenses']
    require(subprocess.run(['git', 'diff', '--quiet', replayed, head, '--', *inputs], cwd=ROOT).returncode == 0
            and not git(['status', '--porcelain', '--untracked-files=no', '--', *inputs]),
            'Clean checkout: build inputs differ from the replayed commit')
    return {'commit': replayed, 'head': head, 'build_inputs_unchanged': True,
            'windows_jar_sha256': jar_sha, 'linux_jar_sha256': linux_sha, 'junit': tests,
            'dependencies': 'downloaded from Maven Central and verified against the lock in both environments'}


def git(arguments):
    return subprocess.run(['git', *arguments], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()


def extensions(base, replay, jar_sha, locked):
    """Recompute the 4 x 8 grid from raw files, without trusting passed=true."""
    source = ROOT/'verify/check_extended_features.py'
    spec = importlib.util.spec_from_file_location('extended_features', source)
    gate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gate)
    tools = [source, ROOT/'verify/config/strict-corpus-lock.json', ROOT/'verify/oracle/extended_features.R',
             ROOT/'verify/oracle/ExtendedShrinkBits.java']
    stages = ['R', 'compile', 'matrix', 'poscounts', 'normal', 'normal-observed',
              'apeglm', 'apeglm-observed', 'ashr', 'ashr-observed']
    require(len(gate.FEATURES) == 8 and len(gate.COMPARISONS) == 4, 'Extension contract drift')
    extras = {}
    for case in ('constant_expr', 'high_count', 'tiny_rand', 'sparse_peaks'):
        path = base/('extras-' + case)
        grid = read(gate.regular(path/'extended.json'))
        require(grid['case'] == case and grid['jar_sha256'] == jar_sha and grid['unchanged'] and grid['passed']
                and [(s['name'], s['exit_code']) for s in grid['stages']] == [(s, 0) for s in stages],
                'Incomplete extension run: ' + case)
        relative = f'verify/corpus/{case}/counts.csv'
        counts = gate.regular(replay/relative)
        require(sha(counts) == locked[relative], 'Extension data drift: ' + case)
        inputs = grid['inputs']
        require(len(inputs) == 6 and sorted(inputs.values()) == sorted(
                [jar_sha, locked[relative], *(sha(t) for t in tools)]), 'Extension inputs changed: ' + case)
        jar = next(key for key in inputs if inputs[key] == jar_sha)
        matrix = next(key for key in inputs if inputs[key] == locked[relative])
        require(matrix in grid['stages'][0]['command'], 'Wrong R extension input: ' + case)
        for stage in grid['stages'][1:]:
            cmd = stage['command']
            cp = cmd[cmd.index('-cp') + 1]
            observed = stage['name'].endswith('-observed')
            expected = jar + ':' + grid['stages'][1]['command'][-2] if observed else jar
            require(cp == expected and (stage['name'] == 'compile' or matrix in cmd),
                    'Wrong extension classpath or input: ' + stage['name'])
        with counts.open(encoding='utf-8', newline='') as stream:
            rows = csv.reader(stream, strict=True)
            samples = next(rows)[1:]
            genes = [row[0] for row in rows]
        require(len(samples) == 12 and genes, 'Empty or malformed extension input')
        gate.inventory(path/'R', {f'{comp}-{f}.{ext}' for comp in gate.COMPARISONS
                                  for f in gate.FEATURES for ext in ('rows', 'cols', 'bits')})
        core_fields = {'results', 'dispersions', 'size_factors'}
        for directory, suffixes in [('matrix', core_fields | {'vst', 'rlog', 'normTransform', 'fpm'}),
                                    ('poscounts', core_fields)]:
            gate.inventory(path/directory, {f'{c}_{s}.csv' for c in gate.COMPARISONS for s in suffixes})
        results = {f: gate.check_feature(path, f, genes, samples) for f in gate.FEATURES}
        require(results == grid['results'] and all(info['passed'] for info in results.values()),
                'Stale or failed extension evidence: ' + case)
        extras[case] = {f: {'passed': True, 'values': info['values'], 'different': info['different'],
                            'pre_export_values': info['raw_bits']['values'] if f in gate.SHRINK else 0}
                        for f, info in results.items()}
    return extras


CLI_REPORT_CASES = {'options': ('constant_expr', 'high_count', 'mid_scale', 'sparse_peaks', 'tiny_rand'),
                    'general-cli': ('mid_scale', 'sparse_peaks')}


def cli_reports(base, replay, jar_sha, locked, cases=None):
    """Recheck the end-to-end command-line runs — size factors, fast vst and
    frozen rlog options (options-*), general designs with a normalization
    matrix and weights (general-cli-*) — from the raw R payloads and the Java
    CSV files, without trusting passed=true in the reports."""
    cases = CLI_REPORT_CASES if cases is None else cases
    out = {}
    for stem, checker, leaf, oracle_name in (('options', 'check_pipeline_options.py', 'pipeline_options.json',
                                              'pipeline_options.R'),
                                             ('general-cli', 'check_general_cli.py', 'general_cli.json',
                                              'general_cli.R')):
        spec = importlib.util.spec_from_file_location(stem.replace('-', '_'), ROOT/'verify'/checker)
        gate = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(gate)
        oracle = ROOT/'verify/oracle'/oracle_name
        out[stem] = {}
        for case in cases.get(stem, ()):
            folder = base/f'{stem}-{case}'
            report = read(folder/leaf)
            relative = f'verify/corpus/{case}/counts.csv'
            require(report['case'] == case and report['jar_sha256'] == jar_sha and report['unchanged']
                    and report['passed'] and not report['failures'], f'Failed {stem} run: ' + case)
            inputs = report['inputs']
            require(sorted(inputs.values()) == sorted([jar_sha, locked[relative], sha(ROOT/'verify'/checker),
                                                       sha(oracle), sha(ROOT/'verify/config/strict-corpus-lock.json')]),
                    f'{stem} inputs changed: ' + case)
            jar = next(path for path in inputs if inputs[path] == jar_sha)
            matrix = next(path for path in inputs if inputs[path] == locked[relative])
            require(sha(replay/relative) == locked[relative] and matrix in report['stages'][0]['command']
                    and [(s['name'], s['exit_code']) for s in report['stages'][:1]] == [('oracle', 0)],
                    f'Wrong {stem} reference: ' + case)
            for stage in report['stages'][1:]:
                cmd = stage['command']
                require(cmd[cmd.index('-cp') + 1] == jar and matrix in cmd, f'Wrong {stem} stage: ' + case)
            values = refused = 0
            for key, result in report['results'].items():
                if stem == 'general-cli':
                    refused += result['r_refused'] is not None
                    require(result['exit_code'] == 0 or result['r_refused'], f'Unmirrored refusal: {case}/{key}')
                else:
                    refused += len(result['r_refused'])
                    require((result['exit_code'] != 0) == bool(result['r_refused']), f'Unmirrored refusal: {case}/{key}')
                for part, outcome in result['tables'].items():
                    if stem == 'general-cli':
                        table, column, _, fields = next(t for t in gate.TABLES if t[2] == part)
                        path, ref = folder/key/table, folder/'ref'/f'{key}-{part}'
                        again = gate.compare(ref, path, column, fields)
                    else:
                        # keys are "<comparison>:sizeFactors|dispersions|results|matrix";
                        # the CSV sits in the setting directory named by `key`
                        name, kind = part.rsplit(':', 1)
                        matrix_csv = kind == 'matrix'
                        ref = folder/'ref'/(f'{name}-{key}' + ('' if matrix_csv else '-' + kind))
                        table = gate.TRANSFORMS[key][0] if matrix_csv else {'sizeFactors': 'size_factors'}.get(kind, kind)
                        path = folder/key/f'{name}_{table}.csv'
                        again = gate.compare(ref, path, 'sample' if kind == 'sizeFactors' else 'gene')
                    require(again == outcome and again['different'] == 0, f'Stale {stem} evidence: {case} {key}')
                    values += again['values']
            out[stem][case] = {'settings': len(report['results']), 'values': values, 'different': 0,
                               'r_refused': refused}
    return out


def apple_extensions(base, replay, jar_sha, locked, period=107):
    """Recompute each period, including diagnostics, logical NA and observer output hashes."""
    source = ROOT/'verify/check_apple_features.py'
    spec = importlib.util.spec_from_file_location('apple_features', source)
    gate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gate)
    case = f'apple{period}'
    relative = f'verify/corpus/{case}'
    path = base/'apple-extensions' if period == 107 else base/'apple-periods'/case
    report = read(gate.ext.regular(path/'apple_features.json'))
    counts, info = (replay/relative/name for name in ('counts.csv', 'sample_info.csv'))
    source_hashes = [sha(source), sha(ROOT/'verify/check_extended_features.py'),
                     sha(ROOT/'verify/oracle/AppleShrinkBits.java'), sha(ROOT/'verify/oracle/apple_features.R'),
                     sha(ROOT/'verify/config/strict-corpus-lock.json')]
    if period != 107:
        source_hashes.append(sha(ROOT/'verify/check_apple_periods.py'))
    require(all(sha(p) == locked[f'{relative}/{p.name}'] for p in (counts, info)), 'Changed apple inputs')
    require(sorted(report['inputs'].values()) == sorted([jar_sha, sha(counts), sha(info), *source_hashes]),
            'Changed apple gate, data or artifact')
    genes, samples, zeros = gate.input_keys(counts, info)
    expected_samples = [f'{group}{period}r{i}' for group in ('BLO','KID') for i in (1,2,3)]
    require(report['case'] == case and samples == expected_samples
            and report['comparison'] == gate.COMP and report['unchanged']
            and report['samples'] == samples and report['genes'] == len(genes) == 45116
            and report['rows_by_zero_count'] == {str(k): v for k, v in zeros.items()}
            and report['jar_sha256'] == jar_sha and report['inventory'] == gate.check_inventory(path),
            'Invalid apple extension inventory')
    names = ['R', 'compile', 'matrix', 'poscounts', 'normal', 'normal-observed',
             'apeglm', 'apeglm-observed', 'ashr', 'ashr-observed']
    require([stage['name'] for stage in report['stages']] == names, 'Missing apple extension stage')
    for stage in report['stages']:
        log = stage['name'] + '.log'
        require(stage['exit_code'] == 0 and stage.get('log', log) == log
                and stage['log_sha256'] == sha(gate.ext.regular(path/log)), 'Failed apple producer')
    results = {name: gate.check_feature(path, name, genes, samples) for name in gate.FEATURES}
    require(len(results) == 10 and results == report['results']
            and report['passed'] == all(v['passed'] for v in results.values()), 'Stale apple feature evidence')
    return {k: {'passed': v['passed'], 'values': v['values'], 'different': v['different'],
                'pre_export_values': v.get('raw_bits', {}).get('values', 0),
                'pre_export_different': v.get('raw_bits', {}).get('different', 0),
                'diagnostics': v.get('diagnostics', {}).get('values', 0)} for k, v in results.items()}


def parallel_runs(base, jar_sha):
    fixture = read(ROOT/'verify/fixtures/three-file/reference.json')['files']
    checker = sha(ROOT/'verify/oracle/ParallelAnalysisCheck.java')
    results = {}
    for platform in ('Windows', 'Linux'):
        path = base/('parallel-' + platform)
        report = read(path/'parallel.json')
        require(report['passed'] and report['jar_sha256'] == jar_sha and report['checker_sha256'] == checker
                and report['workers'] == 8 and report['designs'] == 160000 and report['workflows'] == 16
                and report['files_per_run'] == fixture and len(fixture) == 3, 'Wrong parallel test binding')
        lines = (path/'parallel.log').read_text(encoding='utf-8', errors='replace').splitlines()
        require('DESIGNS workers=8 checked=160000 differences=0 staleAfterEdit=false' in lines
                and lines[-1] == 'PARALLEL workflows=16', 'Incomplete parallel test')
        runs = path/'runs'
        require({p.name for p in runs.iterdir()} == {str(i) for i in range(16)}, 'Parallel run set changed')
        for run in runs.iterdir():
            require(run.is_dir() and not run.is_symlink() and all(not p.is_symlink() for p in run.iterdir())
                    and {p.name: sha(p) for p in run.iterdir()} == fixture, 'Parallel output drift: ' + str(run))
        vm = base/('vm-' + platform)
        report = read(vm/'vm.json')
        expected = {f'cpu-{n}-{mode}-{i}' for n in (1,2,4,8) for mode in ('jit','interpreter') for i in (1,2)}
        require(report['passed'] and report['jar_sha256'] == jar_sha and report['files'] == fixture
                and len(report['runs']) == 16 and {r['id'] for r in report['runs']} == expected,
                'Wrong VM replay scope')
        for run in report['runs']:
            _, cpu, mode, _ = run['id'].split('-')
            cmd = run['command']
            require(run['exit_code'] == 0 and ('-Xint' in cmd) == (mode == 'interpreter')
                    and '-XX:ActiveProcessorCount='+cpu in cmd and '-jar' in cmd,
                    'Wrong VM replay mode')
            paths = list((vm/run['id']).iterdir())
            require(not any(p.is_symlink() for p in paths) and {p.name: sha(p) for p in paths} == fixture,
                    'Changed VM output')
        results[platform] = {'workers': 8, 'designs': 160000, 'workflows': 16, 'files': 48, 'differences': 0,
                             'vm_replay': {'visible_processors': [1,2,4,8], 'jit_and_xint': True, 'files': 48}}
    return results


def gui_runs(base, jar_sha):
    spec = importlib.util.spec_from_file_location('gui_check', ROOT/'verify/check_gui_workflow.py')
    check = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(check)
    summaries = {}
    hashes = None
    for platform in ('Windows', 'Linux'):
        path = base/('gui-' + platform)
        report = read(path/'gui.json')
        current = check.audit(base, path, jar_sha)
        require(all(report[k] == v for k, v in current.items()), 'Stale GUI evidence: ' + platform)
        require(hashes is None or hashes == current['hashes'], 'GUI exports changed across platforms')
        hashes = current['hashes']
        summaries[platform] = {k: current[k] for k in ('api_files', 'csv_files', 'exported_rows', 'cancel_cleanup_ms')}
    return summaries


def desktop_run(base, jar_sha):
    """Re-audit the real wizard run: same JAR, same driver, every step and file verified again."""
    spec = importlib.util.spec_from_file_location('desktop_check', ROOT/'verify/check_gui_desktop.py')
    check = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(check)
    path = base/'gui-desktop'
    report = read(path/'gui-desktop.json')
    require(report['demo_dir'].endswith('/demodata'), 'Desktop wizard was not driven with the demo data')
    current = check.audit(base, path, {'jar': jar_sha, 'driver': sha(ROOT/'verify/oracle/GuiDesktopWizard.java'),
                                      'xvfb': report['xvfb_sha256'], 'twm': report['twm_sha256'],
                                      'demo': report['demo_dir']})
    require(all(report[k] == v for k, v in current.items()), 'Stale desktop GUI evidence')
    return {k: current[k] for k in ('scope', 'steps', 'filtered_rows_at_padj005_lfc05', 'exported_rows',
                                    'exported_up_down')}


def extension_oracles(base, jar_sha):
    expected = {
        'transform': ('558c4aa40f52a22001899fc7a3f00df66a56d848272046068ced4163df716f6f',
                      'TRANSFORM MATH checked=3000000 differences=0 nanPayloads=0',
                      'TM01', ('one-bit', 'nan-payload', 'na-payload', 'truncated')),
        'ashr': ('63e7d1c0a2ec0edd14a4f8921d1fb834e8644ccb072feac3382ad20823d57857',
                 'AS01 cases=9 checked=1040 differences=0 errors=0',
                 'AS01', ('restored-mean', 'one-bit-pi', 'truncated', 'trailing'))}
    for name, (digest, marker, magic, controls) in expected.items():
        path = base/name
        require((path/'jar.sha256').read_text().split()[0] == jar_sha, 'Oracle JAR drift: ' + name)
        require(sha(path/(name+'.bits')) == digest == (path/'oracle.sha256').read_text().split()[0],
                'Oracle reference drift: ' + name)
        for log in [path/'check.log', base/('windows-'+name+'.log')]:
            require(log.read_text().splitlines()[-1] == marker, 'Oracle failed: ' + str(log))
        lines = (base/(name+'.log')).read_text().splitlines()
        for control in controls:
            require(f'{magic} rejected {control}' in lines and (path/(control+'.log')).stat().st_size > 0,
                    'Missing oracle negative control: ' + name + '/' + control)
    return {key: val[0] for key, val in expected.items()}


def intermediate_stages(path, jar_sha):
    audit = read(path/'audit.json')
    require(audit['status'] == 'PASS' and audit['jar_sha256'] == jar_sha == sha(path/'candidate.jar')
            and audit['inputs'] == 37 and audit['cases'] == 30 and audit['Wald'] == 101 and audit['LRT'] == 3
            and audit['stage_values'] == 25340395 and audit['mismatches'] == 0
            and audit['edge']['cases'] == 26 and audit['fallback']['cases'] == 297
            and audit['negative_rejections'] == 15 and audit['edge_fallback_overlap'] == 16,
            'Wrong stage audit scope or candidate')
    require(sha(path/'drivers.json') == audit['drivers_sha256']
            and sha(path/'evidence.sha256') == audit['evidence_sha256'], 'Stage manifest changed')
    for name, digest in read(path/'drivers.json').items():
        require((ROOT/name).resolve().is_relative_to(ROOT) and sha(ROOT/name) == digest,
                'Changed stage driver: ' + name)
    checked = set()
    for line in (path/'evidence.sha256').read_text().splitlines():
        digest, name = line.split('  ', 1)
        file = path/name
        require(name not in checked and file.resolve().is_relative_to(path.resolve()) and not file.is_symlink()
                and sha(file) == digest, 'Bad stage evidence: ' + name)
        checked.add(name)
    require({'candidate.jar','exits.tsv','drivers.json','observations.tsv','completed.tsv','eligible.tsv'} <= checked,
            'Missing stage evidence')
    exits = [row.split('\t') for row in (path/'exits.tsv').read_text().splitlines()]
    require(len(exits) == len({row[0] for row in exits}) == 24
            and all(len(row) == 3 and row[1] == '0' and row[2] == 'success' for row in exits[:9])
            and all(len(row) == 3 and row[1] == '1' and row[0].startswith('controls/') for row in exits[9:]),
            'Stage negative tests not exercised')
    return audit


def collect(base, replay, out, stages):
    require(not out.exists(), 'Evidence directory already exists: ' + str(out))
    jar = base/'build/deseq2-pure-java.jar'
    jar_sha = sha(jar)
    source = base/'deseq2-source.zip'
    require(sha(source) == sha(base/'replay-source.zip'), 'Source ZIPs differ')
    with zipfile.ZipFile(source) as archive:
        manifest = json.loads(archive.read('source-manifest.json'))
        require(set(archive.namelist()) == set(manifest['input_sha256']) | {'source-manifest.json'}, 'Source ZIP contents')
        for name, h in manifest['input_sha256'].items():
            require(h == hashlib.sha256(archive.read(name)).hexdigest() == sha(ROOT/name), 'Source drift: ' + name)
        for name, h in manifest['library_sha256'].items():
            require(h == sha(ROOT/'lib'/name), 'Build dependency drift: ' + name)
    for p in ('second', 'source-build', 'build/dist-pure-java'):
        require(sha(base/p/jar.name) == jar_sha, 'JAR mismatch: ' + p)
    linux_sha = sha(base/'linux-build-1'/jar.name)
    require(linux_sha == sha(base/'linux-build-2'/jar.name), 'Linux rebuild differs')
    inventory = read(base/'inventory-final/inventory.json')
    require(inventory['jar_sha256'] == jar_sha and inventory['class_inventory_passed'], 'Missing package inventory')
    # The licence sign-off is recomputed from the decision record and the NOTICE inside the judged JAR.
    spec = importlib.util.spec_from_file_location('check_package_pure', ROOT/'verify/check_package_pure.py')
    package_tool = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(package_tool)
    with zipfile.ZipFile(jar) as package:
        notice_sha = hashlib.sha256(package.read('NOTICE')).hexdigest()
    signed, problems = package_tool.license_decision(notice_sha)
    require(signed == inventory['license_signoff'] and problems == inventory['license_problems']
            and inventory['license_decision']['sha256'] == sha(ROOT/'verify/config/license-decision.json')
            and notice_sha == inventory['license_decision']['notice_sha256'],
            'Licence decision and inventory disagree')
    require(read(base/'inventory-final/sbom.cdx.json')['metadata']['component']['hashes'][0]['content'] == jar_sha,
            'SBOM does not match JAR')
    suites = {d: junit(base/d/'reports') for d in ('build', 'source-build', 'linux-build-1')}
    require(all(v == suites['build'] for v in suites.values()), 'Different test suites in rebuild')
    revision = clean_checkout(base, jar_sha, linux_sha, suites)
    locked = read(ROOT/'verify/config/strict-corpus-lock.json')['files']
    replay_report = read(replay/'replay.json')
    require(replay_report['sha256'] == locked and replay_report['inputs'] == 37 and replay_report['references'] == 306
            and len(replay_report['commands']) == 7 and not any(c['exit_code'] for c in replay_report['commands']),
            'Incomplete reference replay')
    cores = {os: core(base/(os + '-strict'), jar_sha, locked) for os in ('linux', 'windows')}
    workflows = {name: workflow(base/name, jar_sha, count, direction) for name, count, direction in [
        ('original-true', 12, 'true'), ('original-false', 12, 'false'), ('workflow-high_count', 12, 'true'),
        ('workflow-constant_expr', 12, 'true'), ('tsv-fractional', 3, 'false'),
        ('original-apple85', 3, 'true'), ('original-apple107', 3, 'true'),
        ('original-apple128', 3, 'true'), ('original-apple145', 3, 'true')]}
    for stage in (85, 107, 128, 145):
        record = read(base/f'original-apple{stage}'/'workflow.json')
        cmd = record['stages'][1]['argv']
        file = cmd[cmd.index('-jar')+2]
        require(record['inputs'][file] == locked[f'verify/corpus/apple{stage}/counts.csv'],
                f'Incorrect matrix for apple{stage}')
    windows = read(base/'windows-original.json')
    require(windows == {n: f['reference_sha256'] for n, f in read(base/'original-true/workflow.json')['files'].items()}
            == {p.name: sha(p) for p in (base/'windows-direct').iterdir()}, 'Windows output evidence differs')
    for name in ('offline-Windows', 'offline-Linux', 'source-offline'):
        offline = read(base/name/'offline.json')
        require(offline['passed'] and offline['jar_sha256'] == jar_sha, 'Offline verification: ' + name)
    rejected = read(base/'cli-invalid/rejected.json')
    # The option gate's own case list defines what its report must contain.
    spec = importlib.util.spec_from_file_location('cli_options', ROOT/'verify/check_cli_options.py')
    cli = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cli)
    runs = rejected['rejected']
    planned = [(entry, tuple(flags), why) for entry, flags, _, why in cli.plan(Path('counts.csv'))]
    invalid = [(v['entry'], tuple(v['flags'])) for v in runs if v['why'] == cli.INVALID_VALUE]
    unread = {(v['entry'], tuple(v['flags']), v['why']) for v in runs if v['why'] != cli.INVALID_VALUE}
    require(rejected == read(base/'cli-invalid-linux/rejected.json')
            and sha(base/'cli-invalid-linux/rejected.json') == sha(base/'cli-invalid-win/rejected.json')
            and rejected['jar_sha256'] == jar_sha
            and rejected['input_sha256'] == locked['verify/corpus/sparse_peaks/counts.csv']
            and rejected.get('positive_control_outputs') is True
            and invalid == [(e, f) for e, f, w in planned if w == cli.INVALID_VALUE]
            and unread == {(e, f, w) for e, f, w in planned if w != cli.INVALID_VALUE}
            and len(runs) == len(planned)
            and all(v['returncode'] == 1 and v['outputs'] == 0 for v in runs)
            and all(not any(p.iterdir()) for p in (base/'cli-invalid').iterdir() if p.is_dir()),
            'Missing invalid-option negative controls')
    errors = read(base/'errors/summary.json')
    require(errors['passed'] and len(errors['cases']) == 12 and errors['jar_sha256'] == jar_sha
            and all(c['passed'] for c in errors['cases']), 'Error contract')
    checks = {'windows-cutoff.log': 'COOK_CUTOFF_BITS checked=400002 differences=0',
              'cooks/check.log': 'COOK_CUTOFF_BITS checked=400002 differences=0',
              'ma-plots/check.log': 'MA BYTE PASS cases=8', 'windows-plot-run.log': 'MA BYTE PASS cases=8',
              'ma-plots/negative.log': 'MA mismatched files: 1', 'cooks/negative.log': 'Cook cutoff mismatch count=1',
              'dist/negative.log': 'PGAMMA_FAIL raw-bit mismatches: 1',
              'windows-dist.log': 'bits_equal=275812 mismatches=0', 'dist.log': 'bits_equal=275812 mismatches=0',
              'backend.log': 'PURE BACKEND PASS', 'backend-windows.log': 'PURE BACKEND PASS',
              'features-constant_expr.log': 'PASS=5 FAIL=0', 'features-high_count.log': 'PASS=5 FAIL=0',
              'transform.log': 'TRANSFORM MATH PASS', 'ashr.log': 'AS01 PASS',
              'windows-ashr.log': 'AS01 cases=9 checked=1040 differences=0 errors=0',
              'windows-transform.log': 'TRANSFORM MATH checked=3000000 differences=0 nanPayloads=0',
              'normalization.log': 'NORMALIZATION PASS (88836 raw comparisons and six negative controls)',
              'windows-normalization.log': 'NM01 cases=5 checked=88836 differences=0',
              'quantile/check.log': 'QF02 grouped=447732 supplemental=77940 aux=87085 differences=0',
              'quantile/one-bit.log': 'Quantile raw-bit differences=1',
              'quantile/truncated.log': 'Invalid QF02 header or length',
              'quantile/oracle.log': 'nominal flags disagree = 308708',
              'wald/check.log': 'WD01 groups=924 coefficients=1140 values=351120 differences=0',
              'wald/student-t.log': 'PT checked=366048 differences=0',
              'wald/key.log': 'Unexpected WD01 key/order', 'wald/one-bit.log': 'Wald bit differences=1',
              'wald/student-t-negative.log': 'Student t differences=1',
              'windows-wald.log': 'WD01 groups=924 coefficients=1140 values=351120 differences=0',
              'windows-student-t.log': 'PT checked=366048 differences=0',
              'weights/check.log': 'values=125714  A.beta=0  A.betaVar=0  A.hat=0  A.dev=0  A.iter=0  A.cNum=0'
                                    '  A.cDenom=0  B.initial_lp=0  B.initial_dlp=0  B.last_lp=0  B.last_dlp=0  B.log_alpha=0'
                                    '  B.last_change=0  B.iter=0  B.iter_accept=0  B.grid=0  B.singular=0  C.betaMatrix=0'
                                    '  C.betaSE=0  C.betaConv=0  C.mu=0  C.betaIter=0  C.hat=0  C.logLike=0  ALL BIT-EXACT',
              'weights/one-bit.log': 'AssertionError: weights core mismatch: 1',
              'weights/truncated.log': 'BufferUnderflowException',
              'size-factors/check.log': 'SF01 cases=8 checked=32836 differences=0',
              'size-factors/one-bit.log': 'AssertionError: SF01 mismatches=1',
              'size-factors/truncated.log': 'BufferUnderflowException',
              'vst-rlog/check.log': 'VST/RLOG GOLDEN checked=413345 failedSections=0 scenarios=15',
              'vst-rlog/one-bit.log': 'failedSections=1 ', 'vst-rlog/extra-section.log': 'failedSections=1 ',
              'vst-rlog/truncated.log': 'java.io.EOFException',
              'general-design/check.log': 'TOTAL: values compared 1141285, mismatches 0',
              'general-design/one-bit.log': 'CHECK_FAILED',
              'general-design/truncated.log': 'BufferUnderflowException',
              'dgelsd/check.log': 'TOTAL: values compared 826474, mismatches 0',
              'dgelsd/refuse.log': 'REFUSED cases=84 accepted=0 wrong=0',
              'dgelsd/one-bit.log': 'MISMATCH case=0', 'dgelsd/truncated.log': 'BufferUnderflowException',
              'dgelsd/refuse-negative.log': 'REFUSE_FAILED',
              'dgelsd/standalone-check.log': 'STANDALONE_GPP_MATCHES_RCPP_ORACLE_BYTE_FOR_BYTE',
              'windows-quantile.log': 'QF02 grouped=447732 supplemental=77940 aux=87085 differences=0',
              'acceptance-all.log': 'Ran ', 'linux-benchmark-tests.log': 'Ran '}
    for platform in ('win', 'linux'):
        sub = 'parallel-libm-' + platform
        signature = (base/sub/'check.sha256').read_text().splitlines()
        require([line.split()[0] for line in signature] == [jar_sha, sha(ROOT/'verify/oracle/ParallelLibmCheck.java')],
                'Wrong parallel math binding: ' + platform)
        rows = (base/sub/'check.log').read_text().splitlines()
        require(len(rows) == 3 and all(row.startswith(f'LIBM {fn} workers=4 rows=8000000 differences=0 reference=')
                                       for fn, row in zip(('pow','exp','log'), rows)), 'Incomplete parallel math run')
        checks[sub+'/check.log'] = 'differences=0'
        checks[sub+'/check.sha256'] = jar_sha
        table = 'wt-' + platform + '/'
        signature = (base/table/'check.sha256').read_text().splitlines()
        require([line.split()[0] for line in signature] == [jar_sha, sha(ROOT/'verify/oracle/WriteTableBitsCheck.java'),
                '175e59767546dcd63e206beeb68af7b1ecff781a83906fa3d7f771fe8967a43a'],
                'Wrong write-table oracle binding: ' + platform)
        checks[table+'check.sha256'] = jar_sha
        checks.update({table+'positive.log': 'cases=7477 tables=6427 format_vectors=1050 cells=353949 expected_bytes=6385434 mismatches=0',
                       table+'negative.log': 'MISMATCH case=mixed_special first_byte=0',
                       table+'truncated.log': 'Truncated oracle', table+'trailing.log': 'Trailing oracle bytes',
                       table+'missing.log': 'NoSuchFileException', table+'zero.log': 'Zero oracle cases'})
    checks['parallel-libm-linux/negative.log'] = 'Changed stream:'
    checks['warm-tool-tests.log'] = 'Ran '
    for name, marker in checks.items():
        require(marker in (base/name).read_text(encoding='utf-8', errors='replace'), 'Missing evidence: ' + name)
    require((base/'warm-tool-tests.log').read_text().strip().endswith('OK'), 'Warm runner tests failed')
    launch = base/'launcher-verified'
    launchers = read(launch/'report.json')
    require(launchers['jar_sha256'] == jar_sha and len(launchers['launchers']) == 5, 'Incomplete launcher run')
    for name, result in launchers['launchers'].items():
        leaf = Path(name).name
        script = base/'build/dist-pure-java'/leaf if name.startswith('build/') else ROOT/leaf
        output = launch/(leaf+'.log')
        require(result['exit_code'] == 0 and result['sha256'] == sha(script)
                and result['stdout_sha256'] == sha(output), 'Unbound launcher: ' + name)
        marker = 'Swing GUI' if 'gui' in leaf else 'Usage: java -jar'
        require(marker in output.read_text(), 'Wrong launcher mode: ' + name)
        if leaf.endswith('.sh'):
            require(marker in (launch/('wsl-'+leaf+'.log')).read_text(), 'Wrong WSL launcher: ' + name)
    for sub in ('dist', 'ma-plots', 'cooks'):
        require((base/sub/'jar.sha256').read_text().split()[0] == jar_sha, 'Wrong oracle JAR: ' + sub)
    for name in ('backend.log', 'backend-windows.log'):
        require((base/name).read_text().count('NEGATIVE CONTROL PASS') == 2, 'Missing backend controls: ' + name)
    for log, minimum in (('acceptance-all.log', 46), ('linux-benchmark-tests.log', 37), ('warm-tool-tests.log', 4)):
        text = (base/log).read_text().strip()
        match = re.search(r'^Ran (\d+) tests in [0-9.]+s\s+OK\Z', text, re.MULTILINE)
        require(match and int(match[1]) >= minimum, 'Incomplete test suite: ' + log)
    extras = extensions(base, replay, jar_sha, locked)
    cli = cli_reports(base, replay, jar_sha, locked)
    apples = {f'apple{i}': apple_extensions(base, replay, jar_sha, locked, i) for i in (85, 107, 128, 145)}
    oracle_hashes = extension_oracles(base, jar_sha)
    require(all(v['passed'] and v['different'] == v['pre_export_different'] == 0
                for stage in apples.values() for v in stage.values()), 'Apple extension gate failed')
    internal = intermediate_stages(stages, jar_sha)
    micro = read(base/'psi-micro/summary.json')
    require(micro['status'] == 'passed' and not micro['signoff'] and micro['artifacts']['candidate'] == jar_sha
            and micro['artifacts']['baseline'] == 'fe5ddf4d6386c23f004381550cbd7fce7814948942d69dbfe815f4ff8dc13749'
            and micro['reference_sha256'] == sha(base/'psi-micro/reference.bits')
            == '881c48131adb46b3401eabeafcc0b9f613ae8a753f29dabc8d010da0a684604d'
            and micro['values_per_iteration'] == 399994 and len(micro['processes']) == 12,
            'Invalid isolated kernel measurement')
    for index, process in enumerate(micro['processes']):
        fork = index // 2
        side = ('baseline', 'candidate')[(fork + index) % 2]
        require(process['fork'] == fork and process['side'] == side and process['warmup'] == 5
                and process['measured'] == 20 and len(process['durations_ns']) == 25,
                'Missing kernel timing or wrong order')
        events = (base/'psi-micro'/f'{side}-{fork}.log').read_text().splitlines()
        require(events == [f"{i}\t{ns}\t399994\t{micro['result_signature']}"
                           for i, ns in enumerate(process['durations_ns']) if ns > 0], 'Changed kernel timings')
    psi = read(base/'polygamma/summary.json')
    require(psi == read(base/'psi-win/summary.json') and psi['jar_sha256'] == jar_sha
            and psi['passed'] and psi['mismatches'] == 0 and psi['values'] == 800548 and psi['inputs'] == 400274
            and psi['single_bit_rejected'] and psi['truncations_rejected'] == 3
            and psi['input_sha256'] == sha(base/'polygamma/inputs.bin')
            == '113159f59e28b0e913f464c89893f5c61aaa90bfe1cc4fb40594eed17beb9185'
            and psi['java_sha256'] == psi['r_sha256'] == sha(base/'polygamma/r.bin')
            == sha(base/'polygamma/java.bin') == sha(base/'psi-win/java.bin')
            == '35a667bb23f6b714b106d4ce0dfc500d557e20d5573c733bdc22ea287fd73f79',
            'Incomplete polygamma raw-bit proof')
    for kind in ('quantile', 'wald', 'normalization', 'polygamma', 'weights', 'size-factors', 'vst-rlog',
                 'general-design', 'dgelsd'):
        require((base/kind/'jar.sha256').read_text().split()[0] == jar_sha, 'JAR changed: ' + kind)
    for relative, expected in {
            'normalization/normalization.bits': '8a377c7fea979d3e1ecb3f13f778bda367ab5d69f96121cb12078d05914a346a',
            'quantile/qf02.bits': '3604472150ea61b5d88e798ba6999ee45ae4a644068a91b5c467978d43c555f8',
            'dist/reference/rdist.bits': 'b7b8950cb9b33bb207aa1b2217e99e125cf0e29c92b3604854a0b9037997ca81',
            'wald/student-t.bits': 'f47e2cf2d12e79e77dbfce11ef9a70bfe921b78e8d8a15b619b1578aba6580ff',
            'wald/wald.bits': '445bd1552f3d3fb08e1235257527f432c315729a543727c2f22ba7f1084a3a65',
            'weights/weights_core.bits': 'd956e4bcc9afbea51934b8c693e36fc157cc1e9dea8acf025c5dba81e01d9187',
            'size-factors/sf_oracle.bin': 'b11d87184e22cfdff4f9c36148d4c6c21261690eb929afe3407dcda2c5af13c8'}.items():
        require(sha(base/relative) == expected, 'Distribution or Wald reference changed: ' + relative)
        oracle_hashes[relative] = expected
    for line in (ROOT/'verify/oracle/vst_rlog_golden.sha256').read_text().splitlines():
        digest, name = line.split()
        require(sha(base/'vst-rlog/golden'/name) == digest, 'Transforms reference changed: ' + name)
        oracle_hashes['vst-rlog/golden/' + name] = digest
    for line in (ROOT/'verify/oracle/general_design_golden.sha256').read_text().splitlines():
        digest, name = line.split()
        require(sha(base/'general-design/general_design'/name) == digest, 'General design reference changed: ' + name)
        oracle_hashes['general-design/general_design/' + name] = digest
    # The confirmed thresholds name every scenario that must have been timed.
    thresholds = read(ROOT/'verify/config/performance-thresholds.json')
    reports = {}
    for name in thresholds['scenarios']:
        runs = list((base/('bench-' + name)).glob('fair-bench.*/summary.json'))
        require(len(runs) == 1, 'Expected exactly one timing report: ' + name)
        reports[name] = runs[0]
    stats = {key: benchmark(path, jar_sha, key) for key, path in reports.items()}
    resident = {}
    for case in thresholds['warm_core_scenarios']:
        runs = list((base/('warm-'+case)).glob('fair-bench.*/summary.json'))
        require(len(runs) == 1, 'Expected one resident report for ' + case)
        reports['warm-'+case] = runs[0]
        resident[case] = resident_benchmark(runs[0], jar_sha, case, locked)
    profile = read(base/'jfr/profile.json')
    spec = importlib.util.spec_from_file_location('evaluate_performance', ROOT/'bench/evaluate_performance.py')
    judging = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(judging)
    cold = {name: read(path) for name, path in reports.items()}
    evaluation = judging.evaluate(thresholds, jar_sha, cold, {case: cold['warm-'+case] for case in resident}, profile)
    require(profile['jar_sha256'] == jar_sha and profile['recording_sha256'] == sha(base/'jfr/main.jfr')
            and len(profile['output_sha256']) == 12 and profile['events']['jdk.ExecutionSample'] > 0,
            'Invalid JFR profile')
    for name, digest in profile['output_sha256'].items():
        require(locked[f'verify/corpus/litchi_real/ref/{name}'] == digest == sha(base/'jfr/output'/name),
                'JFR changed the output: ' + name)
    require('TOTAL PASS=1221 FAIL=0 SKIP=0' in (base/'legacy-fixed.log').read_text(), 'Legacy regression incomplete')
    summary = {'schema': 2, 'jar_sha256': jar_sha, 'source_zip_sha256': sha(source),
               'scope': 'rehearsal of the working tree, whose build inputs equal the replayed commit (see git);'
                        ' no release approval',
               'linux_compiler_jar_sha256': linux_sha, 'same_toolchain_reproducible': True,
               'cross_compiler_identical': linux_sha == jar_sha, 'git': revision, 'junit': suites, 'strict_corpus': cores,
               'workflow': workflows, 'windows_de_DE_original_byte_equal': len(windows),
               'error_cases': 12, 'core_profile': replay_report['reference_profile'],
               'two_group_cooks_cutoff_bits': 400002, 'pchisq_and_auxiliary_bits': 275812,
               'ma_plot_cases': 8, 'feature_battery': '5/5 under declared tolerances, constant_expr and high_count',
               'extensions_csv_vs_r_bits': extras, 'legacy_tolerance_metrics': 1221,
               'apple_periods': apples, 'intermediate': internal, 'polygamma': psi,
               'transforms_raw_bits': 3000000, 'ashr_grid_weight_and_posterior_bits': 1040,
               'normalization_raw_bits': 88836, 'parallel': parallel_runs(base, jar_sha),
               'weights_core_raw_bits': 125714, 'size_factors_raw_bits': 32836,
               'vst_rlog_raw_bits': 413345, 'general_design_raw_bits': 1141285, 'headless_gui': gui_runs(base, jar_sha),
               'desktop_gui': desktop_run(base, jar_sha),
               'pipeline_options': cli['options'], 'general_cli': cli['general-cli'],
               'extension_oracle_sha256': oracle_hashes,
               'microbenchmark': {'artifacts': micro['artifacts'], 'scope': micro['scope'],
                                  'statistics': micro['statistics']},
               'benchmarks': stats, 'resident_core': resident, 'separate_profile': 'bench/jfr.json',
               # Judged by bench/evaluate_performance.py against the confirmed thresholds.
               'performance': evaluation,
               'parallel_libm_per_platform': 24000000, 'write_table_cases_per_platform': 7477,
               'license_texts': len(inventory['license_texts']),
               'performance_signoff': evaluation['passed'], 'license_signoff': inventory['license_signoff'],
               'license_decision': inventory['license_decision'], 'release_complete': False,
               'wald_hypotheses': {'design_columns': [2, 4], 'fixed_dispersions': True, 'groups': 924,
                                   'coefficients': 1140, 'result_values': 351120, 'pt_values': 366048},
               'qf02': {'grouped_r_values': 447732, 'additional_valid_log_values': 77940,
                        'auxiliary_values': 87085, 'legacy_nominal_flags_invalid_rows': 308708},
               'weights_core': {'designs': 14, 'genes_per_design': 60, 'weight_patterns': 7, 'values': 125714,
                                'covers': 'fitBeta, fitDisp, fitDispGrid, fitNbinomGLMs optim modes'},
               'size_factors': {'datasets': 8, 'values': 32836,
                                'covers': 'ratio, poscounts, locfunc median/mean, geoMeans, controlGenes,'
                                          ' normMatrix, iterate with its non-convergence error'},
                  'vst_rlog': {'scenarios': 15, 'genes': 2500, 'samples': 12, 'values': 413345,
                               'covers': 'vst nsub 100-1234, blind TRUE/FALSE, three fitTypes, two R errors;'
                                         ' rlog blind=FALSE dispFit reuse, user intercept, user betaPriorVar'},
                  'dgelsd_direction': {'cases': 272, 'bit_exact_cases': 188, 'refused_cases': 84, 'values': 826474,
                                       'covers': 'mixSQP direction step: 188 cases that never take the minimum-norm'
                                                 ' fallback above 25 unknowns match bit for bit (20+12 sizes x 7-11'
                                                 ' structures through n = 200); the 84 cases in which Armadillo calls'
                                                 ' the DGELSD divide-and-conquer path are refused'},
               'general_design': {'cases': 14, 'values': 1141285,
                                  'covers': 'size factors with a normalization matrix, dispersions, Wald, LRT,'
                                            ' outlier replacement and refit, results; weights throughout'},
               'unverified': ['human usability and look-and-feel review of the desktop wizard (GU01 is an automated'
                              ' walk on Xvfb with twm: no multi-select drag, no keyboard-only navigation,'
                              ' no Windows desktop), macOS and hosted CI',
                              'cross-compiler JAR identity: the Linux JDK 11 build of the same commit is reproducible but its class bytes differ from the Windows build',
                              'vst and rlog on a data set with a normalization matrix or observation weights:'
                              ' no entry point offers the combination; addMLE, tidy and format arguments of'
                              ' results() have no counterpart and are refused when passed as options',
                              'arbitrary R locfunc functions (median and mean only), iterate on a dataset carrying'
                              ' normalization factors, single-sample frozen rlog, other public function domains',
                              'ashr when Armadillo would solve the direction step through DGELSD divide and conquer'
                              ' (more than 25 mixture components with a fallback): no Java implementation reproduces'
                              ' the reference bits, so it raises IllegalStateException instead of answering (DG01);'
                              ' the randomized low-rank path is unreachable in the reference profile (irlba 2.4.1'
                              ' errors on R 4.1.2, so mixsqp always uses the full matrix)',
                              'all internal states: see intermediate.exclusions',
                              'the licence decisions of 2026-12-22 were taken by delegation of the project owner and are an'
                              ' engineering judgement, not legal advice; the residual risks stay open: apeglm without a'
                              ' written statement by its authors, the hand-written f2j runtime under a POM declaration,'
                              ' the sRGB profile without explicit terms, unaudited demo data'
                              ' (reference/license-decision.json, docs/LICENSE_REVIEW.md)',
                              'timing outside the scenarios of verify/config/performance-thresholds.json:'
                              ' hundreds of samples, VST/rlog/normal/ashr, multi-factor Wald designs, other platforms;'
                              ' every timed process shares one host with other load']}
    out.mkdir(parents=True)
    def copy(source, name):
        dest = out/name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(source, dest)
        require(sha(dest) == sha(source), 'Copy mismatch: ' + str(dest))
    copy(jar, jar.name)
    copy(source, source.name)
    for name in ('inventory.json', 'sbom.cdx.json'):
        copy(base/'inventory-final'/name, name)
    for name in ('replay.json', 'r-profile.tsv', 'r-session.txt'):
        copy(replay/name, 'reference/'+name)
    for f in (ROOT/'verify/config').glob('*.json'):
        copy(f, 'reference/'+f.name)
    for platform in cores:
        for name in ('manifest.json', 'strict.json', 'status.tsv', 'java-version.log'):
            copy(base/(platform+'-strict')/name, platform+'-strict/'+name)
    for key in workflows:
        copy(base/key/'workflow.json', 'workflow/'+key+'.json')
    for name in ('offline-Windows', 'offline-Linux', 'source-offline'):
        copy(base/name/'offline.json', 'workflow/'+name+'.json')
    for name in ('errors/summary.json', 'cli-invalid/rejected.json', 'windows-original.json', 'junit.log', 'source-junit.log',
                 'linux-source-junit.log', 'build.log', 'rebuild.log', *checks.keys()):
        copy(base/name, 'checks/'+name)
    for name, path in reports.items():
        copy(path, 'bench/'+name+'.json')
    copy(base/'psi-micro/summary.json', 'bench/psi-kernel.json')
    copy(base/'before-after.json', 'bench/before-after.json')
    for name in ('baseline','candidate'):
        for i in range(6):
            copy(base/'psi-micro'/f'{name}-{i}.log', f'bench/psi/{name}-{i}.log')
    copy(base/'jfr/profile.json', 'bench/jfr.json')
    for name in ('status.txt', 'win-jar.sha256', 'linux-jar.sha256', 'win-deps.log', 'linux-deps.log'):
        copy(base/'clean-checkout'/name, 'checks/clean-checkout/'+name)
    copy(base/'jfr/jfr-summary.txt', 'bench/jfr-summary.txt')
    for file in sorted((base/'launcher-verified').iterdir()):
        copy(file, 'checks/launchers/'+file.name)
    for case in extras:
        copy(base/('extras-' + case)/'extended.json', 'extensions/'+case+'.json')
    for case in apples:
        folder = base/'apple-extensions' if case == 'apple107' else base/'apple-periods'/case
        copy(folder/'apple_features.json', 'extensions/'+case+'.json')
    for name in ('audit.json','drivers.json','exits.tsv','evidence.sha256','completed.tsv','observations.tsv',
                 'corpus.log','synthetic.log'):
        copy(stages/name, 'stages/'+name)
    for name in read(stages/'drivers.json'):
        copy(ROOT/name, 'tools/'+name)
    for name in ('verify/collect_candidate.py', 'verify/make_local_delivery.py', 'verify/check_apple_periods.py',
                 'verify/check_cli_options.py',
                 'verify/check_vm_replay.py', 'verify/check_parallel_workflow.py', 'verify/check_gui_workflow.py',
                 'verify/run_scientific_checks.sh', 'bench/summarize_jfr.py', 'bench/test_warm_core.py',
                 'bench/run_psi_kernel.py', 'bench/PsiKernelBenchmark.java', 'verify/check_pipeline_options.py',
                 'verify/check_general_cli.py', 'verify/oracle/run_dgelsd_check.sh',
                 'verify/oracle/DgelsdDirectionCheck.java', 'verify/oracle/dgelsd_corpus.py',
                 'verify/check_gui_desktop.py', 'verify/oracle/GuiDesktopWizard.java',
                 'verify/desktop_xvfb_namespace.sh', 'verify/fetch_private_xvfb.sh',
                 'bench/evaluate_performance.py', 'bench/test_evaluate_performance.py',
                 'verify/make_source_bundle.py'):
        copy(ROOT/name, 'tools/'+name)
    copy(ROOT/'verify/config/performance-thresholds.json', 'reference/performance-thresholds.json')
    copy(ROOT/'verify/config/license-decision.json', 'reference/license-decision.json')
    for name in ('README.md', 'QUICK_START.md', 'docs/SEMANTIC_DIFFS.md', 'docs/LICENSE_REVIEW.md'):
        copy(ROOT/name, name)
    for name in ('polygamma', 'psi-win'):
        copy(base/name/'summary.json', 'checks/'+name+'/summary.json')
        copy(base/name/'java.log', 'checks/'+name+'/java.log')
    for name in ('ashr', 'transform', 'normalization', 'quantile', 'wald', 'weights', 'size-factors', 'vst-rlog',
                 'general-design', 'dgelsd'):
        for log in sorted((base/name).glob('*.log')):
            if name+'/'+log.name not in checks:
                copy(log, 'checks/'+name+'/'+log.name)
    for case in ('constant_expr', 'high_count', 'mid_scale', 'sparse_peaks', 'tiny_rand'):
        copy(base/f'options-{case}'/'pipeline_options.json', f'checks/options-{case}/pipeline_options.json')
    for case in ('mid_scale', 'sparse_peaks'):
        copy(base/f'general-cli-{case}'/'general_cli.json', f'checks/general-cli-{case}/general_cli.json')
    for platform in ('Linux', 'Windows'):
        copy(base/('vm-'+platform)/'vm.json', 'checks/vm-'+platform+'.json')
        copy(base/('gui-'+platform)/'gui.json', 'checks/gui-'+platform+'.json')
        copy(base/('gui-'+platform)/'run.log', 'checks/gui-'+platform+'.log')
    for leaf in ('gui-desktop.json', 'run.log', 'display.log'):
        copy(base/'gui-desktop'/leaf, 'checks/gui-desktop/'+leaf)
    for shot in sorted((base/'gui-desktop/shots').iterdir()):
        copy(shot, 'checks/gui-desktop/shots/'+shot.name)
        for leaf in ('parallel.json', 'parallel.log'):
            copy(base/('parallel-'+platform)/leaf, 'checks/parallel-'+platform+'/'+leaf)
    features = {'schema': 1, 'jar_sha256': jar_sha, 'run_id': base.name,
                'reference': {'R': '4.1.2', 'DESeq2': '1.34.0', 'apeglm': '1.16.0',
                              'ashr': '2.2-63', 'mixsqp': '0.3-54', 'irlba': '2.4.1',
                              'BLAS_LAPACK': '3.10.0 reference', 'platform': 'WSL Ubuntu x86_64',
                              'DESeq2.so': 'Ubuntu r-bioc-deseq2 1.34.0+dfsg-1, RcppArmadillo 0.10.7.3.0'
                                           ' (Armadillo 10.7.3), Rcpp 1.0.7, g++ 11.2.0',
                              'ashr_and_mixsqp': 'built against RcppArmadillo 0.10.8.1.0 (Armadillo 10.8.1)'},
                'scope': 'measured cases only; blind rlog; nonblind VST; coef=2 shrinkage; full-matrix ashr',
                'additional_checks': {'QF02': summary['qf02'], 'WD01': summary['wald_hypotheses'],
                                      'NM01': {'raw_values': 88836, 'evidence': 'checks/normalization.log'},
                                      'TM01': {'raw_values': 3000000, 'evidence': 'checks/transform.log'},
                                      'AS01': {'raw_values': 1040, 'evidence': 'checks/ashr.log'},
                                      'WC01': {**summary['weights_core'], 'evidence': 'checks/weights/check.log'},
                                      'SF01': {**summary['size_factors'], 'evidence': 'checks/size-factors/check.log'},
                                      'VR01': {**summary['vst_rlog'], 'evidence': 'checks/vst-rlog/check.log'},
                                      'GD01': {'values': 1141285, 'cases': 14,
                                               'covers': 'DESeq() on general designs with a normalization matrix and'
                                                         ' observation weights: dispersions, Wald, LRT, outlier'
                                                         ' replacement and results',
                                               'evidence': 'checks/general-design/check.log'},
                                      'DG01': {**summary['dgelsd_direction'], 'evidence': 'checks/dgelsd/check.log'},
                                      'PO01': {'cases': summary['pipeline_options'],
                                               'covers': 'sizeFactors iterate, locfunc mean, geoMeans, controlGenes,'
                                                         ' fast vst, vst nsub, blind vst, rlog frozen dispFit, user'
                                                         ' intercept and betaPriorVar through the command line',
                                               'evidence': 'checks/options-{case}/pipeline_options.json'},
                                      'GC01': {'cases': summary['general_cli'],
                                               'covers': 'GeneralDesignCLI against DESeq() and results(): additive,'
                                                         ' interaction, no-intercept and covariate designs, numeric,'
                                                         ' character and list contrasts, flipped coefficients, LRT with'
                                                         ' contrasts, lfcThreshold, weights, poscounts and nine refusals',
                                               'evidence': 'checks/general-cli-{case}/general_cli.json'},
                                      'GU01': {'steps': summary['desktop_gui']['steps'],
                                               'covers': 'the real DESeqGUI wizard on a private X display, driven by'
                                                         ' OS-level mouse and keyboard events: file choosers, native'
                                                         ' drag-and-drop grouping, combo popups, spinners, menus,'
                                                         ' dialogs, configuration save and load, refusal paths and'
                                                         ' cancellation; every written file equals the R reference',
                                               'evidence': 'checks/gui-desktop/gui-desktop.json'},
                                      'parallel': summary['parallel']},
                'evidence': {case: 'extensions/'+case+'.json' for case in (*extras, *apples)},
                'results': {**extras, **apples},
                'all_passed': all(f['passed'] for stage in (*extras.values(), *apples.values()) for f in stage.values()),
                'release_complete': False,
                'unsupported_or_unverified': summary['unverified']}
    (out/'feature-matrix.json').write_text(json.dumps(features, indent=2)+'\n', encoding='utf-8', newline='\n')
    copy(base/'legacy-fixed.json', 'checks/legacy.json')
    dist = base/'build/dist-pure-java'
    for name, digest in inventory['license_texts'].items():
        require(sha(dist/name) == digest, 'Wrong distribution license: ' + name)
    for item in dist.rglob('*'):
        if item.is_file() and item.name != jar.name:
            copy(item, item.relative_to(dist).as_posix())
    (out/'summary.json').write_text(json.dumps(summary, indent=2, ensure_ascii=False)+'\n', encoding='utf-8', newline='\n')
    lines = [sha(p)+'  '+p.relative_to(out).as_posix() for p in sorted(out.rglob('*')) if p.is_file()]
    (out/'SHA256SUMS').write_text('\n'.join(lines)+'\n', encoding='utf-8', newline='\n')
    print(f'LOCAL EVIDENCE VERIFIED: {len(lines)} files; {jar_sha}; NO RELEASE SIGN-OFF')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--replay', type=Path, required=True)
    parser.add_argument('--stages', type=Path, required=True, help='completed verify/stages/run_stages.py directory')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    try:
        collect(args.run, args.replay, args.out, args.stages)
    except (ValueError, OSError, KeyError, TypeError, zipfile.BadZipFile) as exc:
        sys.exit('EVIDENCE CHECK FAIL: ' + str(exc))
