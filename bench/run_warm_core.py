#!/usr/bin/env python3
"""B1/B2: one resident R worker and one resident JVM, with preloaded count matrices.

The parent issues one step at a time using a monotonic clock. Every fit creates
four new models and returns all the way through results()/BH. Serialization is
measured separately, then compared to the peer AND the frozen strict reference.
No process-start, input-read, peak-RSS or independent-process inference here.
"""
import argparse
import importlib.util
import os
from pathlib import Path
import random
import select
import statistics
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('fair', HERE/'run_fair_benchmark.py')
fair = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fair)
require = fair.require


def exchange(process, request, expected, timeout=600):
    start = time.monotonic_ns()
    if request is not None:
        process.stdin.write((request+'\n').encode('ascii'))
        process.stdin.flush()
    # Workers emit one line per command and are idle until the next command.
    until = time.monotonic()+timeout
    data = bytearray()
    while not data.endswith(b'\n'):
        require(len(data) < 80 and select.select([process.stdout], [], [], max(0, until-time.monotonic()))[0],
                'Worker protocol timeout or oversized response')
        chunk = os.read(process.stdout.fileno(), 128)
        require(chunk, 'Worker exited before '+expected)
        data.extend(chunk)
    elapsed = (time.monotonic_ns()-start) / 1e9
    require(data == (expected+'\n').encode('ascii'), f'Expected {expected!r}, got {data!r}')
    return elapsed


def summary(pairs, seed=20261212, bootstrap=5000):
    """Medians, p95, paired bootstrap intervals and Tukey outlier positions of the 20 measured pairs."""
    require(len(pairs) == 25 and [p['phase'] for p in pairs] == ['warmup']*5 + ['measured']*20,
            'Expected exactly 5 warmup and 20 measured pairs')
    for i, pair in enumerate(pairs):
        require(pair['index'] == i and pair['byte_check']['passed'] and set(pair['runs']) == {'R','Java'},
                'Cannot summarize incomplete work')
        require(all(set(values) == {'fit','write'} and all(0 < t <= 600 for t in values.values())
                    for values in pair['runs'].values()), 'Invalid stage duration')
    rng = random.Random(seed)
    draws = [[rng.randrange(20) for _ in range(20)] for _ in range(bootstrap)]
    result = {'pairs': 20, 'units': 'seconds', 'p95_method': 'linear interpolation / R type 7',
              'ci': {'level': 0.95, 'method': 'paired percentile bootstrap of resident pairs', 'resamples': bootstrap,
                     'seed': seed, 'caveat': 'descriptive; dependent iterations on a shared host limit inference, especially p95'},
              'outliers': "1-based measured pair positions outside Tukey's fences (Q1-1.5 IQR, Q3+1.5 IQR); reported, never excluded"}
    for stage in ('fit','write','fit_plus_write'):
        by_side, resampled = {}, {}
        for side in ('R','Java'):
            rows = [p['runs'][side] for p in pairs[5:]]
            values = [sum(r.values()) if stage == 'fit_plus_write' else r[stage] for r in rows]
            resampled[side] = {'median': [], 'p95': []}
            for draw in draws:
                sample = [values[i] for i in draw]
                resampled[side]['median'].append(statistics.median(sample))
                resampled[side]['p95'].append(fair.percentile(sample, .95))
            q1, q3 = fair.percentile(values, .25), fair.percentile(values, .75)
            by_side[side] = {'median': statistics.median(values), 'p95': fair.percentile(values, .95),
                             'tukey_outlier_pairs': [i + 1 for i, v in enumerate(values)
                                                     if v < q1 - 1.5 * (q3 - q1) or v > q3 + 1.5 * (q3 - q1)],
                             **{stat + '_ci95': [fair.percentile(samples, .025), fair.percentile(samples, .975)]
                                for stat, samples in resampled[side].items()}}
        ratio = {}
        for stat in ('median', 'p95'):
            draws_r = resampled['R'][stat]
            ratio[stat] = by_side['Java'][stat] / by_side['R'][stat]
            samples = [j / r for j, r in zip(resampled['Java'][stat], draws_r)]
            ratio[stat + '_ci95'] = ([fair.percentile(samples, .025), fair.percentile(samples, .975)]
                                     if by_side['R'][stat] > 0 and all(x > 0 for x in draws_r) else None)
        by_side['Java_over_R'] = ratio
        result[stage] = by_side
    return result


def run(args, out, report):
    jar, strict, root = [p.resolve(strict=True) for p in (args.jar,args.strict,args.root)]
    binding = fair.validate_binding(root, jar, strict/'manifest.json', strict/'strict.json')
    workload = fair.validate_case(root, args.case)
    require(args.cpu in os.sched_getaffinity(0), 'Unavailable CPU')
    require(os.pathsep not in str(jar) and os.pathsep not in str(out), 'Ambiguous classpath')
    counts = root/'verify/corpus'/args.case/'counts.csv'
    reference = counts.parent/'ref'
    workers = [HERE/'WarmCoreWorker.java', HERE/'warm_core_worker.R']
    locked = {str(p):fair.sha256(p) for p in [jar, counts, *workers, Path(__file__), Path(fair.__file__)]}
    for p in [counts, *[reference/name for name in fair.EXPECTED]]:
        value = binding['manifest_data']['inputs'][p.relative_to(root).as_posix()]
        require(fair.sha256(p) == value, 'Inputs changed after strict binding')
        locked[str(p)] = value
    require(locked[str(jar)] == binding['jar_sha256'], 'JAR changed after strict binding')
    tools = {key:fair.linux_tool(key) for key in ('taskset','prlimit','java','javac','Rscript')}
    env = fair.controlled_env(out)
    env.update(LANG='C.UTF-8', LC_ALL='C.UTF-8')
    classes = out/'classes'
    classes.mkdir()
    subprocess.run([tools['javac'],'--release','11','-proc:none','-encoding','UTF-8','-cp',str(jar),
                    '-d',str(classes),str(workers[0])], env=env, cwd=out, check=True, timeout=120)
    compiled = classes/'org/deseq2/WarmCoreWorker.class'
    locked[str(compiled)] = fair.sha256(compiled)
    commands = {'R':[tools['Rscript'],'--vanilla',str(workers[1])],
                'Java':[tools['java'],'-Xms256m','-Xmx4096m','-XX:ActiveProcessorCount=1','-XX:+UseSerialGC',
                        '-Djava.util.concurrent.ForkJoinPool.common.parallelism=1','-Ddeseq2.csv.profile=main',
                        '-cp',str(jar)+os.pathsep+str(classes),'org.deseq2.WarmCoreWorker']}
    report.update(cpu=args.cpu, rlimit_as=8192*1024*1024, environment=env, workload=workload, inputs=locked,
                  strict_binding={k:v for k,v in binding.items() if k!='manifest_data'}, commands={}, status='running',
                  # The shared host's load and temperature are recorded, not controlled.
                  host_load={'start': fair.host_load()})
    processes = {}
    try:
        for side, cmd in commands.items():
            (out/side).mkdir()
            command = fair.wrapped_command([*cmd, str(counts), str(out/side),'25'], args.cpu, report['rlimit_as'], tools)
            report['commands'][side] = command
            with (out/(side+'.log')).open('xb') as log:
                proc = subprocess.Popen(command,cwd=out,env=env,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=log)
            processes[side] = proc
            exchange(proc, None, 'READY '+str(workload['genes']))
        for i in range(25):
            order = ['R','Java'] if i % 2 == 0 else ['Java','R']
            pair = {'index':i, 'phase':'warmup' if i < 5 else 'measured', 'order':order, 'runs':{}}
            report['pairs'].append(pair)
            for side in order:
                proc = processes[side]
                pair['runs'][side] = {'fit':exchange(proc, f'FIT {i}', f'FITTED {i}'),
                                      'write':exchange(proc, f'WRITE {i}', f'WRITTEN {i}')}
            pair['byte_check'] = fair.check_pair(out/'R'/str(i), out/'Java'/str(i), reference)
            require(pair['byte_check']['passed'], str(pair['byte_check']['errors']))
            fair.write_json(out/'summary.json',report)
        report['exits'] = {}
        for side, proc in processes.items():
            exchange(proc,'STOP','EXIT')
            proc.stdin.close()
            report['exits'][side] = proc.wait(timeout=60)
            require(report['exits'][side] == 0 and proc.stdout.read() == b'', 'Unclean worker shutdown')
        fair.verify_inventory(locked)
        # Detect later writes into a previously checked directory.
        for i, pair in enumerate(report['pairs']):
            require(pair['byte_check'] == fair.check_pair(out/'R'/str(i), out/'Java'/str(i), reference),
                    'Output changed after pair '+str(i))
        report['statistics'] = summary(report['pairs'])
        report['host_load']['end'] = fair.host_load()
        report['status'] = 'passed'
    finally:
        for proc in processes.values():
            if proc.poll() is None:
                proc.kill()
                proc.wait()
            proc.stdin.close()
            proc.stdout.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar',type=Path,required=True)
    parser.add_argument('--strict',type=Path,required=True)
    parser.add_argument('--root',type=Path,default=HERE.parent)
    parser.add_argument('--case',default='mid_scale')
    parser.add_argument('--cpu',type=int,required=True)
    parser.add_argument('--output-parent',type=Path,required=True)
    args = parser.parse_args()
    require(sys.platform == 'linux', 'Only Linux is supported')
    out = fair.create_output(args.output_parent)
    print('WARM_CORE_RUN',out,flush=True)
    report = {'status':'preflight','pairs':[], 'statistics':None,'performance_signoff':False,
              'scope':'resident preloaded four-comparison core; one process each; dependent iterations; separate writer; shared host, not cold-process or SLA'}
    try:
        run(args,out,report)
    except Exception as exc:
        report.update(status='failed', error=str(exc), statistics=None)
        raise
    finally:
        fair.write_json(out/'summary.json',report)
    print('WARM_CORE_PASS',report['statistics'])


if __name__ == '__main__':
    main()
