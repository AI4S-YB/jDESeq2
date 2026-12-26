#!/usr/bin/env python3
"""Make a deterministic local review ZIP from an audited receipt, not a public release.

No original datasets, private paths, class-loading logs, absolute command lines or
raw recordings are exported. Full evidence remains in the local receipt directory.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import stat
import zipfile


def sha(data):
    return hashlib.sha256(data).hexdigest()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def payload(receipt):
    hashes = {}
    for line in (receipt/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
        digest, key = line.split('  ', 1)
        path = receipt/key
        require(key not in hashes and path.is_file() and not path.is_symlink()
                and path.resolve().is_relative_to(receipt.resolve()) and sha(path.read_bytes()) == digest,
                'Invalid or changed evidence: '+key)
        hashes[key] = digest
    require(set(hashes) == {p.relative_to(receipt).as_posix() for p in receipt.rglob('*')
                            if p.is_file() and p != receipt/'SHA256SUMS'}, 'Receipt inventory changed')
    verdict = json.loads((receipt/'summary.json').read_bytes())
    inventory = json.loads((receipt/'inventory.json').read_bytes())
    jar_name = 'deseq2-pure-java.jar'
    require(hashes[jar_name] == verdict['jar_sha256'] == inventory['jar_sha256'] and
            hashes['deseq2-source.zip'] == verdict['source_zip_sha256'] and inventory['class_inventory_passed'],
            'Mismatched artifact identity')
    require(verdict['release_complete'] is False, 'Expected a non-release local candidate')
    # A licence sign-off is only exported together with the decision record and the NOTICE it names.
    decision = verdict.get('license_decision')
    require((decision is None and verdict['license_signoff'] is False and 'reference/license-decision.json' not in hashes) or
            (isinstance(decision, dict) and hashes.get('reference/license-decision.json') == decision['sha256']
             == inventory['license_decision']['sha256'] and verdict['license_signoff'] is inventory['license_signoff']),
            'Licence decision is not self-consistent')
    # A performance sign-off is only exported together with the judgement that produced it.
    performance = verdict.get('performance')
    require((performance is not None and verdict['performance_signoff'] is performance['passed'] and
             performance['passed'] == all(c['passed'] for c in performance['detail'].values()) and
             performance['jar_sha256'] == verdict['jar_sha256']) or
            (performance is None and verdict['performance_signoff'] is False),
            'Performance verdict is not self-consistent')
    require(len(inventory['license_texts']) == 10 and all(hashes[k] == v for k,v in inventory['license_texts'].items()),
            'Missing license materials')
    matrix = json.loads((receipt/'feature-matrix.json').read_bytes())
    require(matrix['jar_sha256'] == verdict['jar_sha256'] and matrix['all_passed'] and
            sum(len(v) for v in matrix['results'].values()) == 72 and
            all(row['passed'] for case in matrix['results'].values() for row in case.values()) and
            verdict['intermediate']['status'] == 'PASS' and verdict.get('polygamma', {}).get('mismatches') == 0,
            'Incomplete feature, intermediate or polygamma checks')
    # Embed build instructions in the source snapshot only: its relative paths
    # refer to a project checkout, not the top level of this portable directory.
    names = [jar_name, jar_name+'.sha256','deseq2-source.zip','run-pure-java.sh','run-pure-java.bat',
             'README.txt','LICENSE','NOTICE','inventory.json','sbom.cdx.json','reference/pure-java-lock.json',
             'reference/java-upstreams.json','reference/license-decision.json',*inventory['license_texts']]
    files = {name:(receipt/name).read_bytes() for name in names}
    if any(sha(data) != hashes[key] for key,data in files.items()):
        raise ValueError('Receipt changed while preparing delivery')
    # The source launchers target a checkout's build/ subdirectory. Keep the
    # portable launchers adjacent to the executable and quote paths with spaces.
    with zipfile.ZipFile(io.BytesIO(files['deseq2-source.zip'])) as source:
        for ext, old, new in (('sh', b'$here/build/', b'$here/'),
                              ('bat', b'%~dp0build\\', b'%~dp0')):
            launcher = source.read('run_gui_jar.'+ext)
            require(launcher.count(old) == 1, 'Unexpected source GUI launcher')
            launcher = launcher.replace(old, new).replace(b'\r\n', b'\n')
            files['run-gui.'+ext] = launcher.replace(b'\n', b'\r\n') if ext == 'bat' else launcher
    files['LOCAL-REVIEW.txt'] = ("DESeq2 Java 2.0.0 - local verification candidate, not approved for redistribution.\n"
        "Use JDK 11 or 21. Start the GUI with run-gui.bat or run-gui.sh.\n"
        "For the command line run from a fresh result folder:\n"
        "  java -Xmx4g -jar /path/to/deseq2-pure-java.jar counts.csv sample.info comp.info true true\n"
        "  java -Xmx4g -cp /path/to/deseq2-pure-java.jar org.deseq2.gui.DESeqGUI\n"
        "The first flag chooses comma (true) or tab (false). The second selects the first\n"
        "group as denominator (true) or numerator (false). See README.txt and NOTICE.\n"
        "The included deseq2-source.zip is a build snapshot; dependency JARs and full datasets are external.\n"
        "No release sign-off is implied by the checks below. The licence decisions of 2026-12-22 were\n"
        "taken by delegation of the project owner; they are an engineering judgement, not legal advice\n"
        "(checks.json: license_signoff, license_decision; reference/license-decision.json).\n"
        "apeglm was submitted to Bioconductor as \"GPL (>=2)\"; its DESCRIPTION was later pinned to\n"
        "\"GPL-2\" at a reviewer's request (Bioconductor/Contributions issue 446). This work treats\n"
        "apeglm as GPL-2.0-or-later on that basis. Should the apeglm authors object to this\n"
        "treatment, the project will withdraw the apeglm-derived classes or this distribution on\n"
        "request.\n"
        "A performance sign-off, when true, covers only the timed scenarios judged against the\n"
        "confirmed thresholds (checks.json: performance).\n").encode('utf-8')
    summary = {k: verdict[k] for k in ('jar_sha256','source_zip_sha256','strict_corpus','junit','workflow',
              'parallel','headless_gui','desktop_gui','wald_hypotheses','qf02','normalization_raw_bits','benchmarks','resident_core',
              'unverified','license_signoff','license_decision','release_complete','performance_signoff')}
    if performance is not None:
        summary['performance'] = performance
    summary.update(extension_results=verdict['extensions_csv_vs_r_bits'], apple_periods=verdict['apple_periods'],
                   intermediate=verdict['intermediate'], polygamma=verdict['polygamma'],
                   measured_cases_only=True)
    files['checks.json'] = (json.dumps(summary, sort_keys=True, indent=2, allow_nan=False)+'\n').encode('utf-8')
    files['SHA256SUMS'] = ''.join(sha(data)+'  '+key+'\n' for key,data in sorted(files.items())).encode('utf-8')
    return files


def build(receipt, target):
    require(not target.resolve().is_relative_to(receipt.resolve()), 'Do not modify a verified receipt')
    files = payload(receipt)
    with zipfile.ZipFile(target,'x') as z:
        for name,data in sorted(files.items()):
            info = zipfile.ZipInfo(name,(2000,1,1,0,0,0))
            info.create_system = 3
            info.external_attr = (stat.S_IFREG | (0o755 if name.endswith('.sh') else 0o644)) << 16
            z.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    with zipfile.ZipFile(target) as z:
        require(z.namelist() == sorted(files) and all(z.read(k) == v for k,v in files.items()), 'ZIP contents changed')
    print('LOCAL REVIEW ZIP VERIFIED', len(files), 'files;', sha(target.read_bytes()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--receipt',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args = parser.parse_args()
    build(args.receipt,args.out)
