#!/usr/bin/env python3
"""Paired multi-fork diagnostic for the actual MAP half-integer polygamma domain.

This compares two Java implementations. It does not time R, and its times
include raw output storage. R supplies the reference bits before timing starts.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess

HERE = Path(__file__).resolve().parent
REFERENCE = '''
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1]), getRversion() == '4.1.2')
x <- seq(2, 100000, by=.5)
stopifnot(length(x)==199997L)
writeBin(as.double(rbind(x,digamma(x),trigamma(x))),args[1],size=8L,endian='big')
'''


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, required=True)
    parser.add_argument('--candidate', type=Path, required=True)
    parser.add_argument('--cpu', type=int, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    out = args.out.absolute()
    jars = {'baseline':args.baseline.resolve(strict=True), 'candidate':args.candidate.resolve(strict=True)}
    if args.cpu not in os.sched_getaffinity(0) or any(':' in str(p) for p in [out,*jars.values()]):
        raise ValueError('Unavailable CPU or ambiguous classpath')
    out.mkdir()
    (out/'classes').mkdir()
    env = {'PATH':'/usr/bin:/bin','LC_ALL':'C.UTF-8','TZ':'UTC','HOME':str(out),'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'}
    source = HERE/'PsiKernelBenchmark.java'
    expected = out/'reference.bits'
    subprocess.run(['Rscript','--vanilla','-e',REFERENCE,str(expected)], env=env, cwd=out, check=True, timeout=60)
    subprocess.run(['javac','--release','11','-encoding','UTF-8','-proc:none','-cp',str(jars['candidate']),
                    '-d',str(out/'classes'),str(source)], env=env,cwd=out,check=True,timeout=60)
    bound = {p:digest(p) for p in [source,Path(__file__),expected,out/'classes/PsiKernelBenchmark.class',*jars.values()]}
    if bound[jars['baseline']] == bound[jars['candidate']]:
        raise ValueError('Expected distinct JARs')
    report = {'status':'running', 'scope':'B3 Java kernel + binary64 storage, no R timing; dependent iterations',
              'signoff':False, 'cpu':args.cpu, 'reference_sha256':bound[expected],
              'artifacts':{k:bound[p] for k,p in jars.items()}, 'processes':[], 'statistics':None}
    signatures = set()
    values = {name:[] for name in jars}
    try:
        for fork in range(6):
            for label in (list(jars) if fork%2==0 else list(reversed(jars))):
                jar = jars[label]
                cmd = ['taskset','-c',str(args.cpu),'prlimit','--as=2147483648:2147483648','--core=0:0','--',
                       'java','-Xms128m','-Xmx512m','-XX:CompressedClassSpaceSize=128m','-XX:ReservedCodeCacheSize=128m',
                       '-XX:+UseSerialGC','-XX:ActiveProcessorCount=1','-cp',str(jar)+':'+str(out/'classes'),
                       'PsiKernelBenchmark',str(jar),str(expected)]
                proc = subprocess.run(cmd,cwd=out,env=env,capture_output=True,check=False,timeout=180)
                (out/f'{label}-{fork}.log').write_bytes(proc.stdout+proc.stderr)
                proc.check_returncode()
                rows = [line.split('\t') for line in proc.stdout.decode('ascii').splitlines()]
                if len(rows)!=25 or any(len(row)!=4 or int(row[0])!=i or int(row[1])<=0 or int(row[2])!=399994
                                        for i,row in enumerate(rows)):
                    raise ValueError('Incomplete fork result')
                signatures.update(row[3] for row in rows)
                durations = [int(row[1]) for row in rows]
                values[label].append(statistics.median(durations[5:]))
                report['processes'].append({'fork':fork,'side':label,'durations_ns':durations,'warmup':5,'measured':20})
        if len(signatures)!=1 or not all(digest(p)==sha for p,sha in bound.items()):
            raise ValueError('Output signature or input drift')
        report['statistics'] = {name:{'fork_medians_ns':v,'median_of_medians_ns':statistics.median(v)}
                                for name,v in values.items()}
        report.update(status='passed', values_per_iteration=399994, result_signature=signatures.pop())
        print('PSI KERNEL PASS', report['statistics'])
    finally:
        if report['status'] != 'passed':
            report.update(status='failed',statistics=None)
        (out/'summary.json').write_text(json.dumps(report, indent=2,allow_nan=False)+'\n',encoding='utf-8')


if __name__ == '__main__':
    main()
