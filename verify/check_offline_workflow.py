#!/usr/bin/env python3
"""JAR-only offline three-file test. No R, compiler for native code, or original corpus needed.

Regenerate reference hashes only from the R side of check_original_workflow.py
on verify/fixtures/three-file (tab, --ref-at-first false --pdf-epoch 946684801).
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / 'verify/fixtures/three-file'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(directory, expected):
    observed = {p.name for p in directory.iterdir()}
    if observed != set(expected):
        raise ValueError(f'Unexpected inventory in {directory}: {sorted(observed ^ set(expected))}')
    for name, sha in expected.items():
        path = directory / name
        if path.is_symlink() or not path.is_file() or digest(path) != sha:
            raise ValueError('Wrong file or SHA-256: ' + str(path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    out = args.out.absolute()
    out.mkdir()
    inputs = out / '输入 counts \U0001f9ea'
    inputs.mkdir()
    lock = json.loads((FIXTURE/'reference.json').read_bytes())
    if set(lock['inputs']) != {'counts.tsv', 'sample.info', 'comp.info'} or lock['pdf_epoch'] != 946684801:
        raise ValueError('Invalid fixture contract')
    files = {'J15_vs_J21' + suffix for suffix in ('_results.all.xls', '_results.padj01.logFC2.xls', '_MAplot.pdf')}
    if set(lock['files']) != files or set(lock['bits']) != {f + '.bits' for f in files if f.endswith('.xls')}:
        raise ValueError('Missing expected comparisons or pre-formatting hashes')
    for name in lock['inputs']:
        shutil.copyfile(FIXTURE / name, inputs / name)
    verify(inputs, lock['inputs'])
    jar = args.jar.resolve(strict=True)
    initial = digest(jar)
    java, javac = (shutil.which(n) for n in ('java', 'javac'))
    if not java or not javac:
        raise ValueError('Build-time check requires a JDK')
    # Probe and CLI have no R executable on PATH. Run the actual -jar command
    # from outside the repository, then compare the observed API and -Xint too.
    env = {k: v for k, v in os.environ.items() if k.upper() in
           ('SYSTEMROOT', 'WINDIR', 'TEMP', 'TMP', 'TMPDIR', 'HOME', 'USERPROFILE')}
    env.update(PATH=str(Path(java).resolve().parent), LC_ALL='C.UTF-8', LANG='C.UTF-8', TZ='UTC')
    for command in ('R', 'Rscript'):
        if shutil.which(command, path=env['PATH']):
            raise ValueError('Offline Java-only PATH contains ' + command)
    vm = [java, '-Xmx1g', '-Duser.language=de', '-Duser.country=DE',
          '-Djava.awt.headless=true', '-Ddeseq2.pdf.epoch=' + str(lock['pdf_epoch'])]
    # Windows Java launchers can narrow arguments through the ANSI code page.
    # Let the process inherit its Unicode working directory and resolve the
    # relative paths in Java, without dropping the Unicode filesystem exercise.
    argv = [str(Path('..')/name) for name in ('counts.tsv', 'sample.info', 'comp.info')] + ['false', 'false']
    classes, bits = out/'classes', out/'raw'
    classes.mkdir()
    bits.mkdir()
    subprocess.run([javac, '--release', '11', '-encoding', 'UTF-8', '-d', str(classes),
                    '-cp', str(jar), str(ROOT/'verify/oracle/OriginalWorkflowBits.java')],
                   cwd=out, check=True, timeout=120)
    commands = {'cli': [*vm, '-jar', str(jar), *argv],
                'interpreter': [*vm, '-Xint', '-jar', str(jar), *argv],
                'probe': [*vm, '-cp', str(jar)+os.pathsep+str(classes), 'org.deseq2.OriginalWorkflowBits',
                          *argv, os.path.relpath(bits, inputs/'probe')]}
    working_dirs = {}
    for name, command in commands.items():
        cwd = inputs / name
        cwd.mkdir()
        working_dirs[name] = str(cwd)
        log = out / (name + '.log')
        command.insert(1, '-Xlog:class+load=info,class+init=info')
        with log.open('xb') as stream:
            rc = subprocess.run(command, env=env, cwd=cwd, stdout=stream, stderr=subprocess.STDOUT, timeout=120).returncode
        if rc:
            raise RuntimeError(f'{name} exited {rc}: {log}')
        loaded = re.findall(r'\[class,load\s*\]\s+(\S+)\s+source:', log.read_text(errors='replace'))
        if not {'org.deseq2.DiffAnalysis', 'org.deseq2.analysis.ApeglmShrink', 'org.deseq2.analysis.RMaPdf'} <= set(loaded):
            raise ValueError('Missing production workflow classes: ' + name)
        unsafe = [c for c in loaded if c.startswith(('org.netlib.', 'dev.ludovic.netlib.', 'com.github.fommil.netlib.'))
                  and any(marker in c.rsplit('.', 1)[-1] for marker in ('JNI', 'Native', 'InstanceBuilder'))]
        if unsafe:
            raise ValueError('Unexpected backend: ' + str(unsafe))
        verify(cwd, lock['files'])
        cwd.rename(out / name)
        print('OFFLINE', name, '3/3 file hashes match R')
    verify(bits, lock['bits'])
    verify(inputs, lock['inputs'])
    if initial != digest(jar):
        raise ValueError('JAR changed during verification')
    (out/'offline.json').write_text(json.dumps({'jar_sha256': initial, 'files': lock['files'], 'bits': lock['bits'],
        'commands': commands, 'working_directories': working_dirs, 'passed': True}, indent=2) + '\n', encoding='utf-8')
    print('OFFLINE WORKFLOW PASS (including both pre-formatting hashes)', initial)


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, KeyError, RuntimeError, subprocess.SubprocessError) as exc:
        sys.exit('OFFLINE WORKFLOW FAIL: ' + str(exc))
