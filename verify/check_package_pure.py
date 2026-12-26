#!/usr/bin/env python3
"""Check an actual pure Ant JAR against the build's production class tree and dependency lock.

Writes a CycloneDX 1.5 inventory and a validation receipt. This checks the offline
Java dependency closure and resources, not class loading (use
tests/test_pure_java_backend.py too). The licence sign-off is not a property of
the classes: it exists only when verify/config/license-decision.json records a
decision for every open question and names, by SHA-256, the NOTICE inside the JAR.
"""
import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[1]
LOCK = ROOT / 'verify/config/pure-java-lock.json'
UPSTREAMS = ROOT / 'verify/config/java-upstreams.json'
DECISION = ROOT / 'verify/config/license-decision.json'
QUESTIONS = ('project_license', 'apeglm', 'f2j', 'srgb_profile', 'demo_data')
# Left out of the artifact: nothing kept in it references these classes (checked
# below on every class file) and they carry their own license (NOTICE item 7).
EXCLUDED = {'org/netlib/arpack/': 'ARPACK routines of the f2j JAR'}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def license_decision(notice_sha256, record=None, provenance=None):
    """(signed off, problems): the decision must cover every question and name this NOTICE."""
    if record is None:
        if not DECISION.is_file():
            return False, ['no licence decision record']
        record = json.loads(DECISION.read_bytes())
    provenance = json.loads(UPSTREAMS.read_bytes()) if provenance is None else provenance
    decisions = record.get('decisions') or {}
    problems = []
    if record.get('schema') != 1 or record.get('signoff') is not True or not record.get('date'):
        problems.append('no dated licence decision')
    if record.get('notice_sha256') != notice_sha256:
        problems.append('the decision does not name the NOTICE inside the artifact')
    if set(decisions) != set(QUESTIONS) or any(
            not isinstance(decisions[q], dict)
            or not all(decisions[q].get(key) for key in ('decided', 'basis', 'residual_risk')) for q in decisions):
        problems.append('the decision leaves a question open')
    if provenance.get('license_signoff') is not record.get('signoff'):
        problems.append('dependency provenance disagrees with the decision')
    return not problems, problems


def utf8_constants(data):
    """The CONSTANT_Utf8 strings of one class file; the class is not loaded."""
    position = 8    # magic (4) + minor (2) + major (2): the constant pool count follows
    count = int.from_bytes(data[position:position + 2], 'big')
    position += 2
    strings = []
    index = 1
    while index < count:
        tag = data[position]
        position += 1
        if tag == 1:
            size = int.from_bytes(data[position:position + 2], 'big')
            strings.append(data[position + 2:position + 2 + size])
            position += 2 + size
        elif tag in (3, 4):
            position += 4
        elif tag in (5, 6):
            position += 8
            index += 1    # long and double take two constant pool slots
        elif tag in (7, 8, 16, 19, 20):
            position += 2
        elif tag in (9, 10, 11, 12, 17, 18):
            position += 4
        elif tag == 15:
            position += 3
        else:
            raise ValueError('unexpected constant tag %d' % tag)
        index += 1
    return strings


def references_excluded(data):
    """Whether a class file names one of the excluded classes."""
    return any(text.startswith(prefix.encode()) for text in utf8_constants(data) for prefix in EXCLUDED)


def allowed_class(name):
    if not name.endswith('.class'):
        return False
    if any(name.startswith(prefix) for prefix in EXCLUDED):
        return False
    leaf = name.split('/')[-1]
    if name.startswith('org/deseq2/util/PlatformNativeLoader'):
        return False
    return not (name.startswith('dev/ludovic/netlib/') and leaf.startswith(('InstanceBuilder', 'Native', 'JNI')))


def component(filename, entry, digest):
    item = {'type': 'library', 'name': entry['name'], 'version': entry['version'], 'bom-ref': filename,
            'hashes': [{'alg': 'SHA-256', 'content': digest}],
            'properties': [{'name': 'deseq2:included-class-count', 'value': str(entry['classes'])},
                           {'name': 'deseq2:hash-scope', 'value': 'upstream JAR before assembly'}]}
    if 'group' in entry:
        item['group'] = entry['group']
        item['purl'] = f"pkg:maven/{entry['group']}/{entry['name']}@{entry['version']}"
    if 'license' in entry:
        item['licenses'] = [{'license': {'id': entry['license']}}]
    else:
        item['properties'].append({'name': 'deseq2:license-review', 'value': entry['license_review']})
    return item


def inventory(jar_path, classes):
    spec = importlib.util.spec_from_file_location('check_artifact', ROOT/'verify/tests/check_artifact.py')
    checker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(checker)
    checker.check(jar_path)
    lock = json.loads(LOCK.read_bytes())
    require(lock['schema'] == 1 and len(lock['runtime']) == 6 and len(lock['resources']) == 6,
            'Invalid or incomplete pure Java lock')
    jar_sha = sha(jar_path.read_bytes())
    evidence = json.loads((ROOT/'verify/config/java-upstreams.json').read_bytes())
    require(evidence['schema'] == 1 and set(evidence['artifacts']) == set(lock['runtime']),
            'Missing dependency provenance')
    expected = {}
    components = []
    for name, entry in lock['runtime'].items():
        path = ROOT/'lib'/name
        digest = sha(path.read_bytes())
        require(digest == entry['sha256'], f'Changed dependency: {name}')
        with zipfile.ZipFile(path) as dep:
            included = [n for n in dep.namelist() if allowed_class(n)]
            require(len(included) == entry['classes'], f'Wrong class count for {name}')
            for member in included:
                require(member not in expected, 'Duplicate dependency class: ' + member)
                expected[member] = sha(dep.read(member))
                require(not references_excluded(dep.read(member)),
                        'A kept dependency class names an excluded one: ' + member)
        item = component(name, entry, digest)
        origin = evidence['artifacts'][name]
        item['properties'].append({'name': 'deseq2:license-evidence', 'value': origin['basis']})
        if origin['sources_sha256']:
            item['properties'].append({'name': 'deseq2:upstream-source-jar-sha256', 'value': origin['sources_sha256']})
        components.append(item)
    dependency_count = len(expected)
    production = 0
    for f in classes.rglob('*.class'):
        name = f.relative_to(classes).as_posix()
        if not allowed_class(name):
            continue
        source = name.split('$')[0].removesuffix('.class') + '.java'
        require((ROOT/'src/main/java'/source).is_file(), 'Stale class or missing source: ' + name)
        require(name not in expected, 'Shadowed dependency class: ' + name)
        expected[name] = sha(f.read_bytes())
        production += 1
    require(production > 0, 'Empty class tree')
    sources = ROOT / 'src/main/java'
    for source in sources.rglob('*.java'):
        name = source.relative_to(sources).with_suffix('.class').as_posix()
        if allowed_class(name):
            require(name in expected, 'Missing compiled production class: ' + name)
    majors = Counter()
    with zipfile.ZipFile(jar_path) as package:
        actual = {n for n in package.namelist() if n.endswith('.class')}
        require(actual == set(expected), f'Class inventory mismatch: {sorted(actual ^ set(expected))[:10]}')
        attributes = package.read('META-INF/MANIFEST.MF').decode('utf-8').splitlines()
        for key, value in (('Main-Class', lock['main']), ('Implementation-Version', lock['version']),
                           ('Build-Type', 'Pure Java'), ('Native-Dependencies', 'None')):
            require([s for s in attributes if s.lower().startswith(key.lower() + ':')] == [key + ': ' + value],
                    'Missing, duplicate or incorrect manifest attribute: ' + key)
        require(not any(s.lower().startswith('class-path:') for s in attributes), 'External manifest classpath')
        require(lock['main'].replace('.', '/')+'.class' in actual, 'Missing executable entry point')
        for name in actual:
            raw = package.read(name)
            require(len(raw) >= 8 and raw[:4] == b'\xca\xfe\xba\xbe', 'Invalid class: ' + name)
            major = int.from_bytes(raw[6:8], 'big')
            require(45 <= major <= lock['target_class_major'], f'Unsupported class major {major}: {name}')
            require(expected[name] == sha(raw), 'Unexpected class bytes: ' + name)
            require(not any(name.startswith(prefix) for prefix in EXCLUDED) and not references_excluded(raw),
                    'An excluded class, or a reference to one, is in the artifact: ' + name)
            majors[major] += 1
        for name, digest in lock['resources'].items():
            require(sha(package.read(name)) == digest, 'Changed numeric/graphics resource: ' + name)
        for name in ('LICENSE', 'NOTICE'):
            require(package.read(name) == (ROOT/name).read_bytes(), 'Changed ' + name)
        texts = lock['license_texts']
        present = {p for p in package.namelist() if p.startswith('licenses/') and not p.endswith('/')}
        require(len(texts) == 10 and present == set(texts), 'Incomplete third-party license inventory')
        for name, digest in texts.items():
            require(sha(package.read(name)) == digest == sha((ROOT/name).read_bytes()),
                    'Changed third-party license: ' + name)
        signed, problems = license_decision(sha(package.read('NOTICE')))
    require(jar_sha == sha(jar_path.read_bytes()), 'Artifact changed during inspection')
    app = {'name': 'deseq2-pure-java', 'type': 'application', 'version': lock['version'],
           'bom-ref': 'deseq2-pure-java', 'hashes': [{'alg': 'SHA-256', 'content': jar_sha}]}
    sbom = {'bomFormat': 'CycloneDX', 'specVersion': '1.5', 'version': 1, 'metadata': {'component': app},
            'components': components,
            'dependencies': [{'ref': app['bom-ref'], 'dependsOn': [c['bom-ref'] for c in components]}]}
    receipt = {'jar_sha256': jar_sha, 'lock_sha256': sha(LOCK.read_bytes()), 'main': lock['main'],
               'class_majors': dict(majors), 'production_classes': production,
               'dependency_classes': dependency_count, 'resources': lock['resources'],
               'dependency_count': len(components), 'class_inventory_passed': True, 'license_texts': texts,
               'license_signoff': signed, 'license_problems': problems,
               'license_decision': ({'record': 'verify/config/license-decision.json', 'sha256': sha(DECISION.read_bytes()),
                                     'date': json.loads(DECISION.read_bytes()).get('date'),
                                     'notice_sha256': json.loads(DECISION.read_bytes()).get('notice_sha256')}
                                    if DECISION.is_file() else None),
               'release_signoff': False}
    return receipt, sbom


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', required=True, type=Path)
    parser.add_argument('--classes', required=True, type=Path)
    parser.add_argument('--out', required=True, type=Path, help='new directory')
    args = parser.parse_args()
    receipt, sbom = inventory(args.jar, args.classes)
    args.out.mkdir()
    for name, data in [('inventory.json', receipt), ('sbom.cdx.json', sbom)]:
        (args.out/name).write_text(json.dumps(data, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    print('PURE INVENTORY PASS', receipt['jar_sha256'], 'production', receipt['production_classes'],
          'dependency classes', receipt['dependency_classes'], 'major', sorted(receipt['class_majors']),
          'license_signoff', receipt['license_signoff'])


if __name__ == '__main__':
    try:
        main()
    except (OSError, KeyError, ValueError, zipfile.BadZipFile) as e:
        sys.exit('PURE INVENTORY FAIL: ' + str(e))
