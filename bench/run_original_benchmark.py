#!/usr/bin/env python3
"""Paired Linux cold-process timing for the exact original demo (including apeglm + four PDFs).

Admits only a JAR with a complete strict corpus and a passing raw-bit/byte
check_original_workflow.py --ref-at-first true result for the tracked inputs.
Unlike the core benchmark, the original entry points write into their cwd.
An R-only clock shim fixes PDF timestamps inside R, not in the timer or JVM.
"""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('fair', ROOT / 'bench/run_fair_benchmark.py')
fair = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fair)
require = fair.require
EXPECTED = {prefix + suffix for prefix in fair.COMPARISONS for suffix in
            ('_results.all.xls', '_results.padj01.logFC2.xls', '_MAplot.pdf')}
INPUTS = ('gene_count_matrix.csv', 'sample.info', 'comp.info')
RUN_FILES = {'stdout.log', 'stderr.log', 'time.txt', 'run.json', 'tmp'}


def validate_workflow(root, jar, directory):
    log = directory / 'workflow.json'
    w = json.loads(log.read_bytes())
    require(w['passed'] is True and w['inputs_unchanged'] is True and w['ref_at_first'] == 'true'
            and w['pdf_epoch_utc'] == 946684800, 'unverified workflow or wrong demo profile')
    require(set(w['files']) == EXPECTED and w['unexpected'] == {'R': [], 'Java': []}, 'workflow file set')
    stages = [(s['stage'], s['exit_code']) for s in w['stages']]
    require(stages == [('R', 0), ('Java', 0), ('R-bits', 0), ('Java-bits', 0)], 'incomplete workflow stages')
    require(w['inputs'].get(str(jar)) == fair.sha256(jar), 'wrong workflow JAR')
    for path in [root/'demodata'/f for f in (*INPUTS, 'DiffAnalysis.r')] + [root/'verify/oracle/freeze_r_pdf_clock.c']:
        require(w['inputs'].get(str(path)) == fair.sha256(path), 'workflow input changed: ' + str(path))
    bits = w['bits']
    require(bits['passed'] is True and bits['mismatches'] == 0 and bits['observer_outputs_identical'] is True
            and set(bits['tables']) == {n for n in EXPECTED if n.endswith('.xls')}, 'invalid bit gate')
    total = 0
    for name, entry in bits['tables'].items():
        r = directory/'bits/R-raw'/(name + '.bits')
        j = directory/'bits/Java-raw'/(name + '.bits')
        require(entry['passed'] and not entry['different_bits'] and entry['values'] == 5 * entry['rows']
                and w['files'][name]['rows'] == entry['rows'] and entry['java_sha256'] == entry['reference_sha256']
                == fair.sha256(r) == fair.sha256(j), 'wrong pre-formatting result: ' + name)
        total += entry['values']
    require(total == bits['values'] == 505395, 'unexpected number of numeric fields for the frozen demo')
    for side in ('R', 'Java'):
        require({p.name for p in (directory/side).iterdir()} == EXPECTED, 'archived file set changed: ' + side)
        for name in EXPECTED:
            path = directory / side / name
            entry = w['files'][name]
            require(entry['passed'] and path.is_file() and not path.is_symlink()
                    and entry['java_sha256'] == entry['reference_sha256'] == fair.sha256(path),
                    'changed workflow result: ' + str(path))
    return {'workflow': fair.file_record(log), 'raw_values': total, 'file_count': len(EXPECTED),
            'reference': {n: w['files'][n]['reference_sha256'] for n in EXPECTED}}


def check_outputs(directory, reference):
    require({p.name for p in directory.iterdir()} == EXPECTED | RUN_FILES,
            'wrong file inventory: ' + str(directory))
    result = {}
    for name in sorted(EXPECTED):
        path = directory / name
        require(path.is_file() and not path.is_symlink(), 'missing or non-regular output: ' + name)
        result[name] = fair.file_record(path)
        require(result[name]['sha256'] == reference[name], 'R-oracle byte mismatch: ' + str(path))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--strict', type=Path, required=True, help='passing same-JAR 30-case directory')
    parser.add_argument('--workflow', type=Path, required=True, help='same-JAR original-true directory')
    parser.add_argument('--r-libs', type=Path, required=True)
    parser.add_argument('--output-parent', type=Path, default=Path('/tmp'))
    parser.add_argument('--validation-only', action='store_true', help='one checked pair, no statistics')
    parser.add_argument('--cpu', type=int)
    args = parser.parse_args()
    if not sys.platform.startswith('linux'):
        parser.error('Both sides must run on Linux')
    output = fair.create_output(args.output_parent)
    print('ORIGINAL_BENCH_RUN', output, flush=True)
    report = {'scope': 'tracked demo: cold processes, four comparisons, apeglm, eight tables, four PDFs',
              'performance_signoff': False, 'statistics': None, 'pairs': [], 'status': 'preflight',
              'validation_only': args.validation_only}
    path = output/'summary.json'
    fair.write_json(path, report)
    try:
        jar = args.jar.resolve(strict=True)
        strict = args.strict.resolve(strict=True)
        binding = fair.validate_binding(ROOT, jar, strict/'manifest.json', strict/'strict.json')
        report['strict_binding'] = {k: v for k, v in binding.items() if k != 'manifest_data'}
        report['workflow_binding'] = gate = validate_workflow(ROOT, jar, args.workflow.resolve(strict=True))
        epoch = 946684800
        clock_source = ROOT/'verify/oracle/freeze_r_pdf_clock.c'
        clock = output/'clock.so'
        require(not any(c.isspace() or c == ':' for c in str(clock)), 'dynamic loader requires unambiguous clock path')
        subprocess.run(['gcc', '-O2', '-shared', '-fPIC', f'-DPDF_TEST_EPOCH={epoch}',
                        str(clock_source), '-o', str(clock)], check=True)
        demo = ROOT/'demodata'
        source = demo/'DiffAnalysis.r'
        inputs = [demo/name for name in INPUTS]
        inventory = {str(p): fair.sha256(p) for p in [*inputs, source, jar, clock_source, clock,
                     Path(__file__).resolve(), Path(fair.__file__).resolve()]}
        report['sha256'] = inventory
        tools = {k: fair.linux_tool(v) for k, v in (('java', 'java'), ('Rscript', 'Rscript'),
                 ('time', '/usr/bin/time'), ('taskset', 'taskset'), ('prlimit', 'prlimit'), ('env', '/usr/bin/env'))}
        env = fair.controlled_env(output)
        env.update(LANG='C.UTF-8', LC_ALL='C.UTF-8', R_LIBS_USER=str(args.r_libs.resolve(strict=True)))
        cpu = min(os.sched_getaffinity(0)) if args.cpu is None else args.cpu
        require(cpu in os.sched_getaffinity(0), 'invalid CPU')
        settings = dict(env=env, cpu=cpu, memory_bytes=8 * 1024**3, tools=tools, timeout=1800)
        report['controls'] = {'cpu': cpu, 'environment': env, 'rlimit_as': settings['memory_bytes'],
                              'timing': 'GNU time, start to exit. Shared host. No cache flush or fsync.',
                              'pdf_epoch': epoch, 'clock': 'only in R via env; Java via -D; never in GNU time',
                              # The shared host's load and temperature are recorded, not controlled.
                              'host_load': {'start': fair.host_load()}}
        # Preflight the packages in the exact clean environment before the
        # original script can reach its install-on-missing code.
        code = '''stopifnot(getRversion()=="4.1.2", requireNamespace("BiocManager", quietly=TRUE),
          requireNamespace("DESeq2", quietly=TRUE), requireNamespace("apeglm", quietly=TRUE),
          packageVersion("DESeq2")=="1.34.0", packageVersion("apeglm")=="1.16.0",
          packageVersion("RcppNumerical")=="0.7-0",packageVersion("RcppEigen")=="0.3.3.9.1")
          print(sessionInfo())'''
        probes = {'R-version': [tools['Rscript'], '--vanilla', '-e', code], 'java-version': [tools['java'], '-version']}
        report['probes'] = {}
        for label, cmd in probes.items():
            run = fair.run_process(cmd, output/label, label, **settings)
            report['probes'][label] = run
            require(run['process_ok'], 'failed preflight: ' + label)
        argv = [*map(str, inputs), 'true', 'true']
        commands = {'R': [tools['env'], 'LD_PRELOAD=' + str(clock), tools['Rscript'], '--vanilla', str(source), *argv],
                    'Java': [tools['env'], tools['java'], '-Xms256m', '-Xmx4096m', '-XX:ActiveProcessorCount=1',
                             '-XX:+UseSerialGC', f'-Ddeseq2.pdf.epoch={epoch}', '-jar', str(jar), *argv]}
        report['status'] = 'running'
        runs = [('validation', 1)] if args.validation_only else [('warmup', 5), ('measured', 20)]
        for phase, count in runs:
            for i in range(1, count + 1):
                ident = f'{phase}-{i:03d}'
                trial = output/ident
                trial.mkdir()
                pair = {'pair_id': ident, 'phase': phase, 'order': ['R','Java'] if i % 2 else ['Java','R'],
                        'runs': {}, 'admitted': False, 'byte_check': {'passed': False}}
                report['pairs'].append(pair)
                for side in pair['order']:
                    fair.verify_inventory(inventory)
                    rec = fair.run_process(commands[side], trial/side, ident+'/'+side, **settings)
                    pair['runs'][side] = rec
                    require(rec['process_ok'], f'failed run: {ident}/{side}')
                    rec['output_files'] = check_outputs(trial/side, gate['reference'])
                fair.verify_inventory(inventory)
                for name in EXPECTED:
                    raw = (trial/'R'/name).read_bytes()
                    require(raw == (trial/'Java'/name).read_bytes() == (args.workflow/'R'/name).read_bytes(),
                            'raw file mismatch: ' + name)
                pair['byte_check']['passed'] = True
                pair['admitted'] = phase == 'measured'
                for side, rec in pair['runs'].items():
                    rec.update(bytes_verified=True, admitted=pair['admitted'])
                    fair.write_json(trial/side/'run.json', rec)
                fair.write_json(trial/'pair.json', pair)
                fair.write_json(path, report)
                print('PAIR PASS', ident, 'bytes=12/12', {k:r['metrics']['elapsed_seconds'] for k,r in pair['runs'].items()}, flush=True)
        if not args.validation_only:
            measured = [p for p in report['pairs'] if p['admitted']]
            require(len(measured) == 20, 'incomplete measured suite')
            report['statistics'] = fair.summarize(measured)
        report['controls']['host_load']['end'] = fair.host_load()
        report['status'] = 'passed'
        fair.write_json(path, report)
        print('ORIGINAL BENCH PASS', 'validation only' if args.validation_only else '5+20', '(NO RELEASE SIGNOFF)')
    except (KeyError, OSError, ValueError, RuntimeError, subprocess.SubprocessError, KeyboardInterrupt) as error:
        report.update(status='failed', statistics=None, error=str(error))
        fair.write_json(path, report)
        sys.exit('ORIGINAL BENCH FAIL: ' + str(error))


if __name__ == '__main__':
    main()
