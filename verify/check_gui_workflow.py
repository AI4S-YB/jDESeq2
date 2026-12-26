#!/usr/bin/env python3
"""Headless integration check for the GUI adapter against the original demo R runs."""
import argparse
import csv
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT/'demodata'
PROBE = ROOT/'verify/oracle/GuiWorkflowCheck.java'


def sha(path):
    if not path.is_file() or path.is_symlink():
        raise ValueError('Expected regular file: '+str(path))
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_csv(original, exported, filtered):
    count = up = down = 0
    with original.open(encoding='utf-8', newline='') as source, exported.open(encoding='utf-8', newline='') as dest:
        rows = csv.reader(source, delimiter='\t', quoting=csv.QUOTE_NONE, strict=True)
        actual = csv.reader(dest, strict=True)
        for index, (left, right) in enumerate(itertools.zip_longest(rows, actual)):
            require(left is not None and len(left) == 6 and left == right,
                    f'CSV cell or row count mismatch: {exported.name} row {index}')
            if index == 0:
                require(left == ['gene','baseMean','log2FoldChange','lfcSE','pvalue','padj'], 'Bad table schema')
            else:
                count += 1
                if filtered:
                    up += float(left[2]) > 0
                    down += float(left[2]) < 0
    require(count > 0, 'Unexpected empty demo export')
    return count, up, down


def audit(base, out, jar_sha):
    log = (out/'run.log').read_text(encoding='utf-8', errors='replace')
    cancelled = re.findall(r'^CANCEL activeFit=true published=0 cleanup_ms=(\d+)$', log, re.M)
    require(len(cancelled) == 1 and not any((out/'cancelled').iterdir()), 'Incomplete cancellation')
    pairs = [line.split('\t') for line in (DEMO/'comp.info').read_text().splitlines()]
    require(len(pairs) == 4, 'Wrong demo comparison count')
    total = 0
    files = {}
    expected_log = []
    for direction in ('true','false'):
        directory = base/('original-'+direction)
        report = json.loads((directory/'workflow.json').read_bytes())
        require(report['passed'] and report['ref_at_first'] == direction and report['bits']['passed']
                and jar_sha in report['inputs'].values() and len(report['files']) == 12, 'Unbound R workflow')
        api = out/('api-'+direction)
        exports = out/('csv-'+direction)
        require({p.name for p in api.iterdir()} == set(report['files']), 'Wrong API inventory')
        require({p.name for p in exports.iterdir()} == {s+'.csv' for s in report['files'] if s.endswith('.xls')},
                'Missing or extra GUI exports')
        for name, info in report['files'].items():
            digest = sha(api/name)
            require(digest == info['reference_sha256'] == sha(directory/'R'/name), 'Wrong API bytes: '+name)
            files[f'api-{direction}/{name}'] = digest
        for a,b in pairs:
            key = a+'_vs_'+b
            effect = b+'_vs_'+a if direction == 'true' else key
            for filtered in (False, True):
                name = key + ('_results.padj01.logFC2.xls' if filtered else '_results.all.xls')
                path = exports/(name+'.csv')
                files[f'csv-{direction}/{path.name}'] = sha(path)
                n, up, down = verify_csv(directory/'R'/name, path, filtered)
                total += n
                if not filtered:
                    all_rows = n
                else:
                    expected_log.append(f'GUIROW {direction} {key} {effect} {all_rows} {n} {up} {down}')
    require(total == 202189 and [x for x in log.splitlines() if x.startswith('GUIROW ')] == expected_log,
            'Wrong GUI direction, order or gene counts')
    return {'passed': True, 'jar_sha256': jar_sha, 'checker_sha256': sha(PROBE),
            'scope': 'headless GUI adapter, callbacks, real cancellation and full CSV exports; not desktop UI',
            'cancel_cleanup_ms': int(cancelled[0]), 'api_files': 24, 'csv_files': 16, 'exported_rows': total,
            'hashes': files, 'summaries': expected_log}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--workflows', type=Path, required=True, help='parent of original-true and original-false')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    jar, base, out = args.jar.resolve(strict=True), args.workflows.resolve(strict=True), args.out.absolute()
    require(os.pathsep not in str(jar) and os.pathsep not in str(out), 'Ambiguous classpath')
    out.mkdir()
    classes = out/'classes'
    classes.mkdir()
    inputs = {p: sha(p) for p in (jar, PROBE, DEMO/'gene_count_matrix.csv', DEMO/'sample.info', DEMO/'comp.info')}
    env = dict(os.environ, LC_ALL='C.UTF-8', TZ='UTC')
    for key in ('CLASSPATH','LD_PRELOAD','JDK_JAVA_OPTIONS','JDK_JAVAC_OPTIONS','_JAVA_OPTIONS','JAVA_TOOL_OPTIONS'):
        env.pop(key, None)
    subprocess.run(['javac','--release','11','-encoding','UTF-8','-proc:none','-cp',str(jar),'-d',str(classes),str(PROBE)],
                   check=True, cwd=out, env=env, timeout=120)
    command = ['java','-Xmx4g','-Djava.awt.headless=true','-Ddeseq2.pdf.epoch=946684800',
               '-Duser.language=de','-Duser.country=DE','-cp',str(jar)+os.pathsep+str(classes),
               'org.deseq2.gui.panels.GuiWorkflowCheck',str(DEMO),str(out)]
    with (out/'run.log').open('xb') as log:
        subprocess.run(command, env=env, cwd=out, check=True, stdout=log, stderr=subprocess.STDOUT, timeout=600)
    result = audit(base, out, inputs[jar])
    require(all(sha(p) == h for p,h in inputs.items()), 'Inputs changed during GUI check')
    result['command'] = command
    (out/'gui.json').write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print('GUI API PASS files=24 CSV=16 rows=202189 cancelled=1', inputs[jar])


if __name__ == '__main__':
    main()
