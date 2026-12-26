#!/usr/bin/env python3
"""Fail-closed classpath backend test; no JVM-wide native/JIT restrictions.

Production methods and concrete Java backends must execute without loading any
netlib discovery/JNI/native backend class. Negative controls must initialize the
old factories' InstanceBuilder and JNI classes (warnings alone are not evidence).
This tests these executed paths, not every dependency API or JPMS module loading.
"""
import argparse
import os
import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
LOAD = re.compile(r"\[class,load\s*\]\s+(\S+)\s+source:")
INIT = re.compile(r"\[class,init\s*\].*?\bInitializing '([^']+)'")
NETLIB_PREFIXES = ('dev.ludovic.netlib.', 'org.netlib.', 'com.github.fommil.netlib.')
JAVA_CLASSES = {
    'org.deseq2.util.NetlibSolver',
    'dev.ludovic.netlib.blas.DeseqJavaBLAS',
    'dev.ludovic.netlib.blas.Java11BLAS',
    'dev.ludovic.netlib.lapack.DeseqJavaLAPACK',
    'dev.ludovic.netlib.lapack.F2jLAPACK',
    'org.netlib.lapack.Dgetrf',
    'org.netlib.lapack.Dgetri',
}
UNSAFE_INITIALIZERS = {
    'dev.ludovic.netlib.blas.InstanceBuilder',
    'dev.ludovic.netlib.blas.JNIBLAS',
    'dev.ludovic.netlib.lapack.InstanceBuilder',
    'dev.ludovic.netlib.lapack.JNILAPACK',
}


class BackendLeakError(RuntimeError):
    pass


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def reject_native_backends(loaded):
    forbidden = sorted(name for name in loaded
                       if name.startswith(NETLIB_PREFIXES)
                       and any(token in name.rsplit('.', 1)[-1]
                               for token in ('InstanceBuilder', 'JNI', 'Native')))
    if forbidden:
        raise BackendLeakError('Forbidden backend classes loaded: ' + ', '.join(forbidden))


def run_probe(java, classpath, work_dir, mode):
    log = work_dir / (mode + '.log')
    # JIT and normal JVM native libraries remain enabled. Do not force load failure.
    command = [java, '-Xlog:class+load=info,class+init=info', '-cp', classpath,
               'PureJavaBackendProbe', mode]
    with log.open('w', encoding='utf-8') as output:
        result = subprocess.run(command, cwd=work_dir, stdout=output,
                                stderr=subprocess.STDOUT, timeout=120)
    require(result.returncode == 0, f'{mode} exited {result.returncode}; see {log}')
    text = log.read_text(encoding='utf-8', errors='replace')
    loaded = set(LOAD.findall(text))
    initialized = {name.replace('/', '.') for name in INIT.findall(text)}
    require(loaded and initialized, f'Missing class load/init evidence in {log}')
    require(f'BACKEND PROBE PASS {mode}' in text.splitlines(), f'Missing result in {log}')
    return text, loaded, initialized, log


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--classpath', required=True,
                        help='Production JAR or classes/dependencies, using the platform path separator')
    parser.add_argument('--work-dir', type=pathlib.Path,
                        default=ROOT / 'build/backend-review/backend-smoke')
    parser.add_argument('--negative-classpath', default=None,
                        help='Original dependencies for legacy-factory negative controls after loader stripping')
    parser.add_argument('--java', default='java')
    parser.add_argument('--javac', default='javac')
    args = parser.parse_args()
    entries = args.classpath.split(os.pathsep)
    require(all(entries), 'Empty classpath entry is not allowed')
    classpath = os.pathsep.join(str(pathlib.Path(entry).resolve()) for entry in entries)
    work_dir = args.work_dir.resolve()
    classes = work_dir / 'probe-classes'
    classes.mkdir(parents=True, exist_ok=True)
    subprocess.run([args.javac, '--release', '11', '-encoding', 'UTF-8', '-cp', classpath,
                    '-d', str(classes), str(ROOT / 'verify/tests/PureJavaBackendProbe.java')],
                   check=True, cwd=ROOT, timeout=120)
    classpath = str(classes) + os.pathsep + classpath

    text, loaded, initialized, log = run_probe(args.java, classpath, work_dir, 'pure')
    reject_native_backends(loaded)
    for observed, kind in ((loaded, 'loaded'), (initialized, 'initialized')):
        require(JAVA_CLASSES <= observed,
                f'Missing {kind} positive controls: {sorted(JAVA_CLASSES - observed)}; see {log}')
    for marker in ('PRODUCTION INVERT PASS', 'PRODUCTION SANDWICH PASS', 'DGEMM PASS'):
        require(marker in text.splitlines(), f'Missing {marker}; see {log}')
    print(f'PURE BACKEND PASS: production results and Java class load/init controls; {log}')

    # Release archives deliberately omit discovery/JNI loaders. Exercise the
    # forbidden factories using the original dependencies, not by reintroducing
    # these loaders into the positive production classpath.
    negative_entries = (args.negative_classpath.split(os.pathsep)
                        if args.negative_classpath else [str(p) for p in sorted((ROOT / 'lib').glob('*.jar'))])
    require(negative_entries, 'No original dependencies for negative controls')
    negative_cp = os.pathsep.join([str(classes)] +
                                  [str(pathlib.Path(p).resolve()) for p in negative_entries] +
                                  [str(pathlib.Path(p).resolve()) for p in entries])
    for mode in ('legacy', 'java-factory'):
        _, loaded, initialized, log = run_probe(args.java, negative_cp, work_dir, mode)
        require(UNSAFE_INITIALIZERS <= loaded and UNSAFE_INITIALIZERS <= initialized,
                f'{mode} did not initialize all discovery/JNI controls; see {log}')
        try:
            reject_native_backends(loaded)
        except BackendLeakError:
            print(f'NEGATIVE CONTROL PASS: {mode} initialized discovery/JNI and was rejected; {log}')
        else:
            raise RuntimeError(f'{mode} escaped the backend gate; see {log}')


if __name__ == '__main__':
    try:
        main()
    except (OSError, RuntimeError, subprocess.SubprocessError) as error:
        print(f'BACKEND TEST FAIL: {error}', file=sys.stderr)
        sys.exit(1)
