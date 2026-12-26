#!/usr/bin/env python3
"""Check the documented malformed-input exit contract in fresh directories.
Run on WSL/Linux with the verified JAR. This checks exit behavior, not stderr bytes.
A successful positive R control and package version check prevent a broken R
installation from being counted as rejection of malformed data.
"""
import argparse
import csv
import hashlib
import json
import pathlib
import shutil
import subprocess

ROOT = pathlib.Path(__file__).resolve().parent.parent


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jar', type=pathlib.Path, required=True)
    ap.add_argument('--out', type=pathlib.Path, required=True)
    ap.add_argument('--java', default='java')
    ap.add_argument('--rscript', default='Rscript')
    a = ap.parse_args()
    jar = a.jar.resolve(strict=True)
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    with (ROOT/'verify/errors_manifest.csv').open() as f:
        cases = list(csv.DictReader(f))
    if not cases: raise ValueError('Empty error manifest')
    names = [c['case'] for c in cases]
    if len(names) != len(set(names)): raise ValueError('Duplicate error case')
    actual = {p.name for p in (ROOT/'verify/corpus_errors').iterdir() if p.is_dir()}
    if set(names) != actual: raise ValueError('Error corpus differs from manifest')

    def run(label, command):
        with (out/(label+'.log')).open('w') as f:
            result = subprocess.run(command, cwd=ROOT, stdout=f, stderr=subprocess.STDOUT, timeout=180)
        if result.returncode not in (0,1): raise RuntimeError(label+' aborted: '+str(result.returncode))
        return result.returncode

    if run('reference-version', [a.rscript, '-e',
            'stopifnot(getRversion()=="4.1.2", as.character(packageVersion("DESeq2"))=="1.34.0")']):
        raise RuntimeError('Reference environment mismatch')
    control = out/'positive'
    control.mkdir()
    shutil.copyfile(ROOT/'verify/corpus/constant_expr/counts.csv',control/'counts.csv')
    script = str(ROOT/'verify/gen_reference.R')
    if run('r-positive', [a.rscript,script,str(control)]): raise RuntimeError('R positive control failed')
    if run('java-positive', [a.java,'-Xmx4g','-cp',str(jar),'org.deseq2.DESeqAnalysis',
                            str(control/'counts.csv'),str(control/'java')]):
        raise RuntimeError('Java positive control failed')
    results=[]
    for case in cases:
        name=case['case']; work=out/name; work.mkdir()
        original=ROOT/'verify/corpus_errors'/name/'counts.csv'
        if original.is_file(): shutil.copyfile(original,work/'counts.csv')
        jr=run(name+'.java',[a.java,'-Xmx4g','-cp',str(jar),'org.deseq2.DESeqAnalysis',
                            str(work/'counts.csv'),str(work/'java')])
        rr=run(name+'.r',[a.rscript,script,str(work)])
        passed=(jr==int(case['java_expect']=='fail') and rr==int(case['ref_expect']=='fail'))
        results.append({'case':name,'java_exit':jr,'r_exit':rr,'passed':passed})
        print('ERROR CONTRACT',name,'java=',jr,'R=',rr,'PASS' if passed else 'FAIL')
    report={'scope':'documented exit status only; errors text is not byte-compared',
            'jar_sha256':hashlib.sha256(jar.read_bytes()).hexdigest(),'cases':results,
            'passed':all(r['passed'] for r in results)}
    (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    return 0 if report['passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
