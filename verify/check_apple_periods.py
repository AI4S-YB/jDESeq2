#!/usr/bin/env python3
"""Apply the apple107 feature contract unchanged to the other three developmental stages.

The worker's historical 'apple107' banner is not a case identifier: bind every
report to the supplied counts and metadata hashes AND the six exact sample names.
"""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('apple', HERE/'check_apple_features.py')
apple = importlib.util.module_from_spec(spec)
spec.loader.exec_module(apple)
ext = apple.ext
PERIODS = (85,128,145)


def sample_keys(period, folder):
    genes, samples, zeros = apple.input_keys(folder/'counts.csv', folder/'sample_info.csv')
    if len(genes) != 45116 or samples != [f'{group}{period}r{r}' for group in ('BLO','KID') for r in range(1,4)]:
        raise ValueError('Wrong apple period inputs: ' + str(period))
    return genes, samples, zeros


def run(period, data, jar, expected, out, env):
    case = f'apple{period}'
    folder = data/'verify/corpus'/case
    counts, info = folder/'counts.csv', folder/'sample_info.csv'
    lock = HERE/'config/strict-corpus-lock.json'
    oracle = HERE/'oracle/apple_features.R'
    observer = HERE/'oracle/AppleShrinkBits.java'
    sources = (jar, counts, info, lock, oracle, observer, Path(__file__), Path(apple.__file__), Path(ext.__file__))
    initial = {str(p): ext.digest(ext.regular(p)) for p in sources}
    hashes = json.loads(lock.read_bytes())['files']
    if initial[str(jar)] != expected or any(initial[str(p)] != hashes[p.relative_to(data).as_posix()] for p in (counts, info)):
        raise ValueError('Unbound artifact or counts: ' + case)
    genes, samples, zeros = sample_keys(period, folder)
    out.mkdir()
    stages = []
    for name, cmd in apple.commands(jar, counts, info, out, oracle, observer):
        if ext.digest(jar) != expected:
            raise ValueError('Artifact drift before '+name)
        log = out/(name+'.log')
        with log.open('xb') as stream:
            status = subprocess.run(cmd, cwd=out, env=env, stdout=stream, stderr=subprocess.STDOUT, timeout=900).returncode
        stages.append({'name':name, 'command':cmd, 'exit_code':status, 'log_sha256':ext.digest(log)})
    inventory = ext.checked(apple.check_inventory, out)
    results = {k:apple.check_feature(out,k,genes,samples) for k in apple.FEATURES}
    unchanged = all(ext.digest(ext.regular(p)) == initial[str(p)] for p in sources)
    passed = unchanged and inventory['passed'] and all(s['exit_code'] == 0 for s in stages) and all(v['passed'] for v in results.values())
    report = {'case':case, 'comparison':apple.COMP, 'samples':samples, 'genes':len(genes), 'rows_by_zero_count':zeros,
              'jar_sha256':expected, 'inputs':initial, 'stages':stages, 'unchanged':unchanged, 'inventory':inventory,
              'results':results, 'passed':passed}
    (out/'apple_features.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(case, 'PASS' if passed else 'FAIL', 'features',sum(v['passed'] for v in results.values()),
          'all_zero',zeros.get(6,0), 'differences', {k:(v.get('different'),v.get('first'),v.get('error'))
                                                    for k,v in results.items() if not v['passed']},flush=True)
    return passed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--jar-sha256', required=True)
    parser.add_argument('--data-root', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    jar, data, dest = args.jar.resolve(strict=True), args.data_root.resolve(strict=True), args.out.absolute()
    if os.pathsep in str(jar) or os.pathsep in str(dest):
        raise ValueError('Ambiguous classpath')
    dest.mkdir()
    env = dict(os.environ,TZ='UTC',LC_ALL='C.UTF-8',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    for key in ('JAVA_TOOL_OPTIONS','JDK_JAVA_OPTIONS','JDK_JAVAC_OPTIONS','_JAVA_OPTIONS','CLASSPATH','LD_PRELOAD'):
        env.pop(key,None)
    results = [run(i,data,jar,args.jar_sha256,dest/f'apple{i}',env) for i in PERIODS]
    return 0 if all(results) else 1


if __name__ == '__main__':
    sys.exit(main())
