#!/usr/bin/env python3
"""Generate the frozen 30-case inputs and R references in a new directory.

Use the locked Linux/WSL reference runtime. The apple source is user-supplied;
neither it nor any existing corpus or reference is written. No cache is used.
A successful replay requires all original hashes, not just agreement between
newly generated Java and R results.
"""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
VERIFY = ROOT / 'verify'
PROFILE = VERIFY / 'config/core-reference-profile.json'
LOCK = VERIFY / 'config/strict-corpus-lock.json'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def strict_module():
    spec = importlib.util.spec_from_file_location('compare_strict', VERIFY / 'compare_strict.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def reference_env(profile):
    # Rscript --vanilla does not clear library or loader environment overrides.
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(('R_', 'LD_', 'GLIBC_TUNABLES', 'KMP_', 'OMP_'))}
    env.update(profile['environment'])
    # No implicit packages from the caller's personal R library.
    env['R_LIBS_USER'] = ''
    return env


def check_profile(profile, path):
    seen = {'setting': {}, 'package': {}, 'binary': {}}
    for line in path.read_text(encoding='utf-8').splitlines():
        kind, name, value = line.split('\t')
        if name in seen[kind]:
            raise ValueError(f'duplicate profile entry: {kind}/{name}')
        seen[kind][name] = value
    for kind, expected in (('setting', profile['settings']), ('package', profile['packages']),
                           ('binary', profile['binaries'])):
        if set(seen[kind]) != set(expected):
            raise ValueError(f'incomplete or unexpected {kind} profile entries')
        for name, value in expected.items():
            actual = seen[kind][name]
            if kind == 'binary':
                actual = digest(Path(actual))
            if value != actual:
                raise ValueError(f'reference {kind}/{name}: expected {value!r}, got {actual!r}')
    return seen


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--apple-source', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True, help='new data root (must not exist)')
    args = parser.parse_args()
    # Never create bytecode files under the source tree during replay.
    sys.dont_write_bytecode = True
    comparator = strict_module()
    lock, inputs, refs = comparator.frozen_files(ROOT)
    profile = json.loads(PROFILE.read_bytes())
    env = reference_env(profile)
    if profile['schema'] != 1 or platform.system() != 'Linux' or platform.machine() != 'x86_64':
        raise ValueError('Replay needs the frozen x86-64 Linux reference profile')
    if platform.python_version() != profile['python']:
        raise ValueError('Corpus generator needs Python ' + profile['python'])
    flags = [set(line.split(':', 1)[1].split()) for line in Path('/proc/cpuinfo').read_text().splitlines()
             if line.startswith('flags')]
    if not flags or any(not set(profile['cpu_flags']) <= cpu for cpu in flags):
        raise ValueError('Missing reference CPU flags: ' + ', '.join(profile['cpu_flags']))
    glibc = subprocess.check_output(['dpkg-query', '-W', '-f=${Version}', 'libc6'],
                                    env=env, text=True).strip()
    if glibc != profile['glibc_package']:
        raise ValueError(f'glibc package mismatch: {glibc}')

    apple = args.apple_source.resolve(strict=True)
    litchi = ROOT / 'demodata/gene_count_matrix.csv'
    sources = {'apple': apple, 'litchi': litchi}
    for name, path in sources.items():
        if digest(path) != lock['sources'][name]:
            raise ValueError(f'wrong {name} input (SHA-256): {path}')
    out = args.out.absolute()
    out.mkdir()   # No partial or prior output may be reused.

    scripts = ['gen_corpus.py', 'prep_apple.py', 'capture_core_reference.R', 'gen_reference.R',
               'gen_reference_apple.R', 'gen_reference_apple_lrt.R', 'gen_reference_rep7x7.R',
               'compare_strict.py', Path(__file__).name]
    paths = [VERIFY / name for name in scripts] + [LOCK, PROFILE]
    drivers = {p.relative_to(ROOT).as_posix(): digest(p) for p in paths}
    commands = []

    def run(label, *argv):
        cmd = [str(a) for a in argv]
        log = out / (label + '.log')
        print(label + ' → ' + str(log), flush=True)
        with log.open('xb') as stream:
            result = subprocess.run(cmd, cwd=out, env=env, stdout=stream, stderr=subprocess.STDOUT)
        commands.append({'stage': label, 'argv': cmd, 'exit_code': result.returncode})
        if result.returncode != 0:
            raise ValueError(f'{label} exited {result.returncode}: {log}')

    run('reference-profile', 'Rscript', '--vanilla', VERIFY / 'capture_core_reference.R', out)
    settings = check_profile(profile, out / 'r-profile.tsv')
    (out / 'demodata').mkdir()
    shutil.copyfile(litchi, out / 'demodata/gene_count_matrix.csv')
    run('synthetic-inputs', sys.executable, '-IB', VERIFY / 'gen_corpus.py', out)
    case = out / 'verify/corpus/litchi_real'
    case.mkdir()
    shutil.copyfile(out / 'demodata/gene_count_matrix.csv', case / 'counts.csv')
    run('apple-inputs', sys.executable, '-IB', VERIFY / 'prep_apple.py', '--source', apple, '--root', out)
    comparator.verify_hashes(out, {p: lock['files'][p] for p in inputs})
    print(f'INPUTS MATCH frozen hashes: {len(inputs)} files', flush=True)

    run('reference-four-comparisons', 'Rscript', '--vanilla', VERIFY / 'gen_reference.R', '--all', out)
    run('reference-rep7x7', 'Rscript', '--vanilla', VERIFY / 'gen_reference_rep7x7.R', 'rep7x7')
    run('reference-apple-stages', 'Rscript', '--vanilla', VERIFY / 'gen_reference_apple.R', '--root', out)
    run('reference-apple-factorial', 'Rscript', '--vanilla', VERIFY / 'gen_reference_apple_lrt.R', out)

    actual = {p.relative_to(out).as_posix() for p in (out / 'verify/corpus').rglob('*.csv')}
    if actual != inputs | refs:
        raise ValueError(f'corpus inventory mismatch: missing={sorted((inputs | refs)-actual)}, '
                         f'unexpected={sorted(actual-(inputs | refs))}')
    comparator.verify_hashes(out, lock['files'])
    comparator.verify_hashes(ROOT, drivers)
    for name, path in sources.items():
        if digest(path) != lock['sources'][name]:
            raise ValueError(f'{name} source changed during replay')
    commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
    with (out / 'replay.json').open('x', encoding='utf-8') as stream:
        json.dump({'reference_profile': profile['id'], 'observed': settings, 'glibc_package': glibc,
                   'git_head': commit, 'driver_sha256': drivers, 'source_sha256': lock['sources'],
                   'commands': commands, 'cases': len(comparator.CASES), 'inputs': len(inputs),
                   'references': len(refs), 'sha256': lock['files']}, stream, indent=2, sort_keys=True)
        stream.write('\n')
    print(f'CORE REFERENCE REPLAY PASS cases={len(comparator.CASES)} inputs={len(inputs)} references={len(refs)}')


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        sys.exit(f'CORE REFERENCE REPLAY FAIL: {exc}')
