#!/usr/bin/env python3
"""Place the locked dependency JARs into a lib directory, verifying every SHA-256.

Usage: python3 -IB verify/fetch_dependencies.py --lib DIR [--from-dir TRUSTED_LIB | --base-url URL]

Without --from-dir the JARs are downloaded from Maven Central (or --base-url).

The eight JARs a clean checkout needs (six runtime dependencies named in
verify/config/pure-java-lock.json and the JUnit 4 / Hamcrest test JARs) are
copied from a trusted directory or downloaded from a Maven repository. Either
way a file must hash to the locked value before it replaces anything in DIR;
a mismatch discards the file and fails. Nothing is executed.
"""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import sys
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
LOCK = ROOT / 'verify/config/pure-java-lock.json'
TEST_COORDINATES = {'junit-4.13.2.jar': ('junit', 'junit', '4.13.2'),
                    'hamcrest-core-1.3.jar': ('org.hamcrest', 'hamcrest-core', '1.3')}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def required():
    """name -> (group, artifact, version, sha256) for every JAR a checkout needs."""
    spec = importlib.util.spec_from_file_location('bundle', ROOT / 'verify/make_source_bundle.py')
    bundle = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bundle)
    jars = {name: (entry['group'], entry['name'], entry['version'], entry['sha256'])
            for name, entry in json.loads(LOCK.read_bytes())['runtime'].items()}
    for name, digest in bundle.TEST_JARS.items():
        group, artifact, version = TEST_COORDINATES[name]
        jars[name] = group, artifact, version, digest
    return jars


def install(target, digest, write):
    """Let write(path) produce a candidate file; keep it only when it hashes to digest."""
    target = Path(target)
    if target.is_file() and sha(target.read_bytes()) == digest:
        return 'present'
    temporary = target.with_name(target.name + '.part')
    try:
        write(temporary)
        if sha(temporary.read_bytes()) != digest:
            raise ValueError(f'{target.name}: SHA-256 differs from the lock')
        temporary.replace(target)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    return 'verified'


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--lib', type=Path, required=True)
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--from-dir', type=Path, help='directory holding the trusted JARs')
    source.add_argument('--base-url', help='Maven repository, default ' + 'https://repo.maven.apache.org/maven2')
    args = parser.parse_args()
    args.lib.mkdir(parents=True, exist_ok=True)
    jars = required()
    for name, (group, artifact, version, digest) in sorted(jars.items()):
        if args.from_dir:
            origin = args.from_dir / name
            state = install(args.lib / name, digest, lambda path, origin=origin: shutil.copyfile(origin, path))
        else:
            url = f"{(args.base_url or 'https://repo.maven.apache.org/maven2').rstrip('/')}/" \
                  f"{group.replace('.', '/')}/{artifact}/{version}/{artifact}-{version}.jar"

            def download(path, url=url):
                with urllib.request.urlopen(url, timeout=300) as response, path.open('wb') as out:
                    shutil.copyfileobj(response, out)
            state = install(args.lib / name, digest, download)
        print(state, name, digest[:16])
    print(f'DEPENDENCIES OK jars={len(jars)} lib={args.lib}')
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError) as error:
        sys.exit('DEPENDENCIES FAIL: ' + str(error))
