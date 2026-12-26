#!/usr/bin/env python3
"""Exercise shared designs and independent concurrent analyses in a single production JVM."""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('offline', HERE/'check_offline_workflow.py')
offline = importlib.util.module_from_spec(spec)
spec.loader.exec_module(offline)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', required=True, type=Path)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    out = args.out.absolute()
    if os.pathsep in str(jar) or os.pathsep in str(out):
        raise ValueError('Ambiguous Java classpath')
    out.mkdir()
    classes = out/'checker'
    classes.mkdir()
    fixture = offline.FIXTURE
    inputs = json.loads((fixture/'reference.json').read_bytes())
    expected = inputs['files']
    if len(expected) != 3 or inputs['pdf_epoch'] != 946684801:
        raise ValueError('Incomplete offline fixture')
    digest = offline.digest
    checker = HERE/'oracle/ParallelAnalysisCheck.java'
    locked = {p: digest(p) for p in (jar, checker, fixture/'reference.json')}
    for name, sha in inputs['inputs'].items():
        locked[fixture/name] = sha
    env = os.environ.copy()
    for name in ('CLASSPATH', 'JAVA_TOOL_OPTIONS', 'JDK_JAVA_OPTIONS', 'JDK_JAVAC_OPTIONS', '_JAVA_OPTIONS', 'LD_PRELOAD'):
        env.pop(name, None)
    def run(cmd, log):
        if any(digest(p) != h for p,h in locked.items()):
            raise ValueError('JAR, observer or fixture changed')
        with log.open('xb') as stream:
            subprocess.run(cmd, cwd=out, env=env, stdout=stream, stderr=subprocess.STDOUT, check=True, timeout=240)
    run(['javac', '--release', '11', '-encoding', 'UTF-8', '-proc:none', '-cp', str(jar), '-d', str(classes),
         str(checker)], out/'compiler.log')
    # Irrelevant corpus CLI properties must not contaminate the original three-file workflow.
    vm = ['java', '-Xmx2g', '-Djava.awt.headless=true', '-Duser.language=de', '-Duser.country=DE',
          '-Ddeseq2.pdf.epoch=946684801', '-Ddeseq2.lfcThreshold=1', '-Ddeseq2.useT=true',
          '-Ddeseq2.altHypothesis=less', '-cp', str(jar)+os.pathsep+str(classes),
          'org.deseq2.analysis.ParallelAnalysisCheck', str(fixture), str(out/'runs')]
    run(vm, out/'parallel.log')
    log = (out/'parallel.log').read_text(encoding='utf-8', errors='replace').splitlines()
    if 'DESIGNS workers=8 checked=160000 differences=0 staleAfterEdit=false' not in log or log[-1] != 'PARALLEL workflows=16':
        raise ValueError('Incomplete design or workflow check')
    if {p.name for p in (out/'runs').iterdir()} != {str(i) for i in range(16)}:
        raise ValueError('Incorrect number of concurrent workflows')
    for i in range(16):
        directory = out/'runs'/str(i)
        if directory.is_symlink():
            raise ValueError('Unexpected link to another run')
        offline.verify(directory, expected)
    if any(digest(p) != h for p,h in locked.items()):
        raise ValueError('Input drift during parallel run')
    report = {'jar_sha256': locked[jar], 'checker_sha256': locked[checker], 'workers': 8, 'designs': 160000,
              'workflows': 16, 'files_per_run': expected, 'command': vm, 'passed': True}
    (out/'parallel.json').write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    print('PARALLEL PASS designs=160000 files=48', locked[jar])


if __name__ == '__main__':
    main()
