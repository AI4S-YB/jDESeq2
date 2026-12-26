#!/usr/bin/env python3
"""Fresh R/Java internal-stage audit on the locked Linux profile, not an end-to-end release test.

  taskset -c 16-18 python3 -IB verify/stages/run_stages.py --jar JAR --out NEW_DIR \
      [--sha256 EXPECTED] [--data-root ROOT_CONTAINING_VERIFY_CORPUS]

The original corpus and the project are read-only. All captures, classes and logs
are under NEW_DIR. No existing oracle outputs, candidate classes or user references
are inputs. Every expected rejection needs both a nonzero exit and the right reason.
"""
import argparse
from collections import Counter
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import re
import struct
import subprocess
import sys
from urllib.parse import unquote

HERE = Path(__file__).resolve().parent
VERIFY = HERE.parent
ROOT = VERIFY.parent
PROFILE = VERIFY / 'config/core-reference-profile.json'
LOCK = VERIFY / 'config/strict-corpus-lock.json'
# Freeze the R invocation inventory and fallback row IDs, never Java results.
INVENTORY = {
    'observations.tsv': '006ef3c79098545ba6c4105d6c3bf9ab92393d2cdd557764fa349c0e521a4c2f',
    'completed.tsv': '29842aa3731b03dd864a851bc60f70f7743ac511353379e88797617445c6e56a',
    'eligible.tsv': '2fec71ae9c92644bc36441ea28cf05fc68ddaedf4d89bd012556f007e82aa3d1',
}
BETA = dict(OLS_start=2158125, beta_mat=2158125, beta_var_mat=2158125, hat_diagonals=9526044,
            deviance=611346, iter=611346, contrast_num=611346, contrast_denom=611346)
DISP = 'initial_lp initial_dlp last_lp last_dlp log_alpha last_change iter iter_accept'.split()


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_helper(name):
    spec = importlib.util.spec_from_file_location(name, VERIFY / (name + '.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def verify_profile(profile):
    need(profile['schema'] == 1 and platform.system() == 'Linux' and platform.machine() == 'x86_64'
         and platform.python_version() == profile['python'], 'wrong Linux/Python profile')
    flags = [set(s.split(':')[1].split()) for s in Path('/proc/cpuinfo').read_text().splitlines()
             if s.startswith('flags')]
    need(flags and all(set(profile['cpu_flags']) <= f for f in flags), 'missing CPU flags')
    glibc = subprocess.check_output(['dpkg-query', '-W', '-f=${Version}', 'libc6'], text=True).strip()
    need(glibc == profile['glibc_package'], 'wrong glibc: ' + glibc)
    load_helper('replay_core_reference').check_profile(profile, Path('r-profile.tsv'))


class Runner:
    def __init__(self, profile):
        self.env = {k: v for k, v in os.environ.items() if not k.startswith(
            ('R_', 'LD_', 'GLIBC_TUNABLES', 'KMP_', 'OMP_', 'CLASSPATH', 'JAVA_TOOL_OPTIONS',
             'JDK_JAVA_OPTIONS', '_JAVA_OPTIONS'))}
        self.env.update(profile['environment'])
        self.env['R_LIBS_USER'] = os.environ.get('R_LIBS_USER', str(Path.home() / 'Rlibs'))
        self.env.update(dict.fromkeys(('TMPDIR', 'TMP', 'TEMP'), str(Path.cwd() / 'tmp')))
        self.java = ['java', '-Xmx1536m', '-Djava.io.tmpdir=' + self.env['TMPDIR']]

    def run(self, name, args, reject=None):
        log = Path(name + '.log')
        print(name, flush=True)
        with log.open('xb') as stream:
            proc = subprocess.run(args, env=self.env, stdout=stream, stderr=subprocess.STDOUT)
        with Path('exits.tsv').open('a') as f:
            print(name, proc.returncode, reject or 'success', sep='\t', file=f)
        text = log.read_text(encoding='utf-8')
        if reject:
            need(proc.returncode > 0 and reject in text, f'negative control failed: {log}, expected {reject}')
        else:
            need(proc.returncode == 0, f'{name} exited {proc.returncode}; see {log}')
        return text

    def check(self, mode, path, reject=None):
        name = 'controls/' + Path(path).stem if reject else mode
        main = 'OptimBits' if mode in ('edge', 'fallback') else 'StageBits'
        trace = [] if reject else [f'-Xlog:class+load=info:file={mode}.classes']
        text = self.run(name, [*self.java, *trace, '-cp', 'candidate.jar:classes', main, mode, path], reject)
        if not reject:
            verify_loading(mode)
        return text


def verify_loading(mode):
    expected = {'corpus': ['analysis.FitBetaCore', 'analysis.FitDispCore', 'analysis.NegativeBinomialGLM'],
                'synthetic': ['analysis.FitDispCore']}.get(mode, [
                    'analysis.FitBetaCore', 'analysis.NegativeBinomialGLM', 'math.Lbfgsb', 'math.ArmaLapack',
                    'analysis.LRTTest'])
    loaded = set()
    host = 'org.deseq2.analysis.NegativeBinomialGLM'
    for line in Path(mode + '.classes').read_text().splitlines():
        if ' org.deseq2.' not in line and ' org.apache.commons.math3.' not in line:
            continue
        prefix, source = line.split(' source: ')
        cls = prefix.split()[-1]
        if cls.startswith(host + '$$Lambda$') and source == host and host in loaded:
            continue  # invokedynamic callback synthesized from the already verified JAR host
        need(unquote(source) == 'file:' + str(Path.cwd() / 'candidate.jar'), 'unexpected class source: ' + line)
        loaded.add(cls)
    need(all('org.deseq2.' + key in loaded for key in expected), 'missing class trace: ' + mode)


def stage_counts(text, synthetic):
    prefix, count, grids = ('synthetic', 41600, 16640) if synthetic else ('real', 815982, 17296)
    expected = {prefix + '_disp/' + field: count for field in DISP}
    expected[prefix + '_grid/exp_log_alpha'] = grids
    if not synthetic:
        expected.update({'beta/' + field: n for field, n in BETA.items()})
    rows = re.findall(r'^FIELD (\S+) (\d+)$', text, re.M)
    need(len(rows) == len(expected) and {k: int(v) for k, v in rows} == expected, 'stage field coverage')
    return sum(expected.values())


def optim_counts(text, edge):
    cases, post, full, ordinary, fg, ne, fields, total = ((26, 25, 17, 1, 552, 2814, 62, 14314) if edge else
                                                        (297, 297, 297, 0, 7091, 35683, 58, 193033))
    need(f'OPTIM_CHECK cases={cases} post={post} full={full} ordinary={ordinary} mismatches=0' in text
         and f'INTERMEDIATE production_FG={fg} replay_evaluations={ne} FD_probes={ne-fg}' in text,
         'optimizer coverage')
    rows = re.findall(r'^CHECK +(\S+) +values=(\d+) mismatches=0$', text, re.M)
    need(len(rows) == len(dict(rows)) == fields and sum(int(v) for k, v in rows) == total,
         'optimizer field totals')
    return dict(cases=cases, optim=post, full=full, ordinary=ordinary, production_FG=fg,
                replay_evaluations=ne, FD_probes=ne-fg, checks_including_state_and_repeats=total)


def controls(runner):
    """Mutate copies only. The first beta case is a 66-row complete invocation."""
    def reject(name, mode, content, reason):
        path = Path('controls', name + '.bad')
        with path.open('xb') as f:
            f.write(content if isinstance(content, bytes) else content.encode())
        runner.check(mode, path, reason)

    def flip(buf, k):
        b = bytearray(buf)
        b[k] ^= 1
        return bytes(b)

    beta = Path('beta/sparse_peaks.J15_vs_J21.04.beta.bin').read_bytes()
    reject('beta-raw', 'beta-control', flip(beta, -8), 'gene=65 contrast_denom')
    reject('beta-short', 'beta-control', beta[:-1], 'beta length')
    disp = Path('fitdisp.bin').read_bytes()
    # Skip the column-major design block, then 48-byte settings and la/pm arrays.
    pos = 4
    for _ in range(26):
        n, p, g = struct.unpack_from('<3i', disp, pos)
        pos += 12 + 8*(n*p + 2*g*n + 2*g)
    pos += 4
    first = pos + 48 + 16*160
    grid = pos + 260*(48 + 80*160)
    need(struct.unpack_from('<i', disp, grid)[0] == 104, 'grid offset')
    reject('disp-empty', 'synthetic', bytes(8), 'unexpected header')
    reject('disp-no-grid', 'synthetic', disp[:grid]+bytes(4), 'unexpected header')
    reject('disp-junk', 'synthetic', disp+b'!', 'trailing bytes')
    reject('disp-raw', 'synthetic', flip(disp, first), 'gene=0 initial_lp')
    reject('grid-raw', 'synthetic', flip(disp, -8), 'gene=159 exp_log_alpha')
    edge = Path('edge.bits').read_text()
    for key, field in [('BETA_LOG2', 'endpoint/betaLog2'), ('VALUE', 'replay/value'),
                       ('START', 'boundary/startPolicy'), ('OPTIM_COUNTS', 'replay/fncount'),
                       ('EVAL_P_F', 'replay/FD_f')]:
        lines = edge.splitlines()
        active = False
        for i, line in enumerate(lines):
            tokens = line.split()
            if tokens[0] == 'CASE':
                active = tokens[-1] == '1'
            if active and tokens[0] == key:
                j = 6 if key == 'EVAL_P_F' else 1  # second callback's f, for p=2
                tokens[j] = (str(int(tokens[j])+1) if key == 'OPTIM_COUNTS'
                             else f'{int(tokens[j], 16)^1:016x}')
                lines[i] = ' '.join(tokens)
                break
        else:
            raise ValueError('missing control target ' + key)
        reject(key, 'edge', '\n'.join(lines)+'\n', 'MISMATCH ' + field)
    last = edge.index('CASE endpoint_upper_bound')
    reject('wrong-end', 'edge', edge.replace('END sparse_peaks/J15_vs_J21/SP0000', 'END bad'), 'END label')
    reject('drop-last', 'edge', edge[:last], 'MISMATCH coverage')
    reject('duplicate', 'edge', edge[:last]+edge[edge.index('CASE endpoint_lower_bound'):last], 'label or coverage')
    return len(list(Path('controls').glob('*.log')))


def audit_run(args, audit):
    drivers = [PROFILE, LOCK, VERIFY/'compare_strict.py', VERIFY/'capture_core_reference.R',
               VERIFY/'replay_core_reference.py', *sorted(HERE.glob('*.R')), *sorted(HERE.glob('*.java')),
               Path(__file__).resolve()]
    hashes = {f.relative_to(ROOT).as_posix(): digest(f) for f in drivers}
    with Path('drivers.json').open('x') as f:
        json.dump(hashes, f, indent=2)
    audit['drivers_sha256'] = digest('drivers.json')
    profile = json.loads(PROFILE.read_bytes())
    strict = load_helper('compare_strict')
    lock, inputs, _ = strict.frozen_files(ROOT)
    expected = {name: lock['files'][name] for name in inputs}
    strict.verify_hashes(args.data_root, expected)
    need(len(expected) == 37, 'incomplete input lock')
    for sub in ('classes', 'empty', 'tmp', 'beta', 'real', 'controls'):
        Path(sub).mkdir()
    jar = Path('candidate.jar')
    with jar.open('xb') as stream:
        stream.write(args.jar.read_bytes())
    need(digest(jar) == audit['jar_sha256'], 'JAR changed during snapshot')
    runner = Runner(profile)
    runner.run('profile', ['Rscript', '--vanilla', VERIFY/'capture_core_reference.R', Path.cwd()])
    verify_profile(profile)
    audit.update(profile=profile['id'], inputs=len(expected), cpus=sorted(os.sched_getaffinity(0)))
    runner.run('compile', ['javac', '--release', '11', '-encoding', 'UTF-8', '-proc:none', '-implicit:none',
                           '-classpath', jar, '-sourcepath', 'empty', '-d', 'classes',
                           HERE/'StageBits.java', HERE/'OptimBits.java'])
    runner.run('synthetic-R', ['Rscript', '--vanilla', HERE/'synthetic.R', Path.cwd()])
    synthetic = stage_counts(runner.check('synthetic', 'fitdisp.bin'), True)
    runner.run('corpus-R', ['Rscript', '--vanilla', HERE/'capture.R', args.data_root, Path.cwd()])
    for name in ('observations.tsv', 'completed.tsv'):
        need(digest(name) == INVENTORY[name], 'unexpected R invocation inventory: ' + name)
    with Path('observations.tsv').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    need({r['file'] for r in rows} == {str(p) for sub in ('real','beta') for p in Path(sub).iterdir()},
         'incomplete or unexpected binary inventory')
    corpus = stage_counts(runner.check('corpus', 'observations.tsv'), False)
    need(digest('eligible.tsv') == INVENTORY['eligible.tsv'], 'unexpected rowsForOptim')
    audit.update(cases=30, Wald=101, LRT=3, stage_values=corpus+synthetic, beta_fields=BETA,
                 disp_fields=DISP, grid_field='exp(log_alpha)',
                 corpus={k: dict(calls=sum(r['step']==k for r in rows),
                                 rows=sum(int(r['G']) for r in rows if r['step']==k))
                         for k in ('beta','disp','grid')},
                 synthetic=dict(seed=20261125, designs=26, disp_calls=260, disp_rows=41600,
                                grid_calls=104, grid_rows=16640, repeated_setting='8=5'))
    runner.run('optim-R', ['Rscript', '--vanilla', HERE/'optim.R', Path.cwd()])
    for mode in ('edge','fallback'):
        audit[mode] = optim_counts(runner.check(mode, mode+'.bits'), mode=='edge')

    def blocks(name):
        data = Path(name).read_text().split('\nCASE ')[1:]
        return [z.split('\nEND ')[0].split('\n',1)[1] for z in data]

    need(not (Counter(blocks('edge.bits')[1:17])-Counter(blocks('fallback.bits'))), 'edge subset mismatch')
    audit.update(edge_fallback_overlap=16, optim_fields='OLS lambdaNat IRLS projected-start FG(p,f) '
                 'replay(FD p,f;par,value,fail,fncount=R fn/gr) W XtWX inverse sigma beta SE muRaw mu '
                 'deviance hats iterations convergence', negative_rejections=controls(runner))
    need(audit['negative_rejections'] == 15, 'control coverage')
    strict.verify_hashes(args.data_root, expected)
    need(digest(jar) == digest(args.jar) == audit['jar_sha256'], 'JAR changed during audit')
    need(all(digest(ROOT/k) == v for k,v in hashes.items()), 'driver changed during audit')
    with Path('evidence.sha256').open('x') as f:
        for path in sorted(Path('.').rglob('*')):
            if path.is_file() and path.name != f.name and 'tmp' not in path.parts:
                print(digest(path), ' '+str(path), file=f)
    audit.update(status='PASS', mismatches=0, evidence_sha256=digest('evidence.sha256'))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--sha256', help='optional externally pinned SHA-256; always record and bind the actual digest')
    parser.add_argument('--out', type=Path, required=True, help='new or empty directory outside project and data roots')
    parser.add_argument('--data-root', type=Path, default=Path(os.environ.get('DATA_ROOT', ROOT)))
    args = parser.parse_args()
    sys.dont_write_bytecode = True
    args.jar = args.jar.resolve(strict=True)
    args.data_root = args.data_root.resolve(strict=True)
    sha = digest(args.jar)
    need(args.sha256 is None or args.sha256.lower() == sha, 'wrong candidate SHA-256: ' + sha)
    out = args.out.resolve()
    need(not args.out.is_symlink() and not any(out.is_relative_to(d) for d in (ROOT, args.data_root)),
         'output must be outside project and data roots')
    os.umask(0o077)
    out.mkdir(exist_ok=True)
    need(not any(out.iterdir()), 'output directory is not empty')
    os.chdir(out)
    audit = dict(status='FAIL', jar_sha256=sha, comparison='raw binary64 or exact integer; unweighted QR',
                 exclusions=['last_d2lp (857582 R-only values)', 'pre-exp grid log_alpha', 'weighted/non-QR',
                             'nonzero optim failure states', 'solver-internal gradient arrays'])
    try:
        audit_run(args, audit)
    except Exception as exc:
        audit['error'] = str(exc)
        raise
    finally:
        with Path('audit.json').open('x') as stream:
            json.dump(audit, stream, separators=(',', ':'), allow_nan=False)
            stream.write('\n')
        print(audit['status'], sha, out/'audit.json', flush=True)


if __name__ == '__main__':
    main()
