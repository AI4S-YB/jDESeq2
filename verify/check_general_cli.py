#!/usr/bin/env python3
"""End-to-end gate for org.deseq2.GeneralDesignCLI (general designs, a
normalization-factor matrix and observation weights through the whole
pipeline) against DESeq2 1.34.0 on R 4.1.2.

verify/oracle/general_cli.R runs DESeq() and results() on a locked 12-sample
corpus matrix for every case, writes the sample table and the factor files
the Java command line consumes, and stores each numeric vector as raw
doubles. The Java CLI is then run once per case and every CSV cell it writes
is compared as a binary64 word.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import struct
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
R_NA_LOW = 0x7a2


def is_nan(wanted):
    word = struct.unpack('>Q', wanted)[0]
    return word >> 52 == 0x7ff and word & 0xfffffffffffff


def is_r_na(wanted):
    """R_IsNA: a NaN whose low word is 1954, whatever the quiet bit."""
    word = struct.unpack('>Q', wanted)[0]
    return is_nan(wanted) and word & 0xffffffff == R_NA_LOW
CASES = {
    'additive': ('~stage+genotype', []),
    'interaction_coef': ('~stage*genotype', ['-Ddeseq2.coef=stagelate.genotypeT']),
    'interaction_contrast': ('~stage*genotype', ['-Ddeseq2.contrast=0,1,1,1']),
    'nointercept': ('~0+stage+genotype', []),
    'nf_weights': ('~stage+genotype', ['-Ddeseq2.normMatrix={inp}/norm_matrix.csv', '-Ddeseq2.weights={inp}/weights.csv']),
    'lrt': ('~stage*genotype', ['-Ddeseq2.lrt.reduced=~stage']),
    'twogroup': ('~stage', []),
    'covariate': ('~dose+stage', []),
    'threshold': ('~stage', ['-Ddeseq2.lfcThreshold=0.5', '-Ddeseq2.altHypothesis=greater']),
    'weights_threshold': ('~stage', ['-Ddeseq2.weights={inp}/weights.csv', '-Ddeseq2.lfcThreshold=0.5']),
    'poscounts': ('~stage+genotype', ['-Ddeseq2.sfType=poscounts']),
    'rank_linear': ('~stage+genotype+batch', []),
    'rank_zero': ('~genotype*vial', []),
    # character contrasts (verify/oracle/general_cli.R lists what each one exercises)
    'charcontrast_base': ('~stage+genotype', ['-Ddeseq2.contrast=stage,late,early']),
    'charcontrast_swap': ('~stage+genotype', ['-Ddeseq2.contrast=stage,early,late']),
    'charcontrast_nobase': ('~line+stage', ['-Ddeseq2.contrast=line,L3,L2']),
    'nointercept_first': ('~0+stage+genotype', ['-Ddeseq2.contrast=stage,late,early']),
    'nointercept_swap': ('~0+stage+genotype', ['-Ddeseq2.contrast=genotype,J,T']),
    'lrt_contrast': ('~stage*genotype', ['-Ddeseq2.lrt.reduced=~stage', '-Ddeseq2.contrast=stage,early,late']),
    'lrt_contrast_nobase': ('~line+stage', ['-Ddeseq2.lrt.reduced=~line', '-Ddeseq2.contrast=line,L3,L2']),
    'lrt_threshold': ('~stage*genotype', ['-Ddeseq2.lrt.reduced=~stage', '-Ddeseq2.lfcThreshold=0.5']),
    'contrast_samelevel': ('~stage', ['-Ddeseq2.contrast=stage,late,late']),
    'contrast_badlevel': ('~stage+genotype', ['-Ddeseq2.contrast=stage,late,nope']),
    'nointercept_badlevel': ('~0+stage+genotype', ['-Ddeseq2.contrast=stage,late,nope']),
    'contrast_allzero': ('~stage', ['-Ddeseq2.contrast=0,0']),
    # the remaining results() and DESeq() arguments of the command line
    'fitlocal': ('~stage+genotype', ['-Ddeseq2.fitType=local']),
    'fitmean': ('~stage+genotype', ['-Ddeseq2.fitType=mean']),
    'cooks_inf': ('~stage+genotype', ['-Ddeseq2.cooksCutoff=Inf']),
    'nofilter': ('~stage+genotype', ['-Ddeseq2.independentFiltering=false']),
    'alpha05': ('~stage+genotype', ['-Ddeseq2.alpha=0.5']),
    'given_sf': ('~stage+genotype', ['-Ddeseq2.sizeFactors={inp}/size_factors.csv']),
    'useT_contrast': ('~stage*genotype', ['-Ddeseq2.contrast=0,1,1,1', '-Ddeseq2.useT=true']),
    'refit': ('~stage+genotype', ['-Ddeseq2.minReplicatesForReplace=3']),
    'lrt_refit': ('~stage*genotype', ['-Ddeseq2.lrt.reduced=~stage', '-Ddeseq2.minReplicatesForReplace=3']),
    # list contrasts
    'listcontrast': ('~stage*genotype', ['-Ddeseq2.contrast=list:stagelate.genotypeT~stage_late_vs_early']),
    'listcontrast_values': ('~stage*genotype', ['-Ddeseq2.contrast=list:stage_late_vs_early+genotype_T_vs_J~stagelate.genotypeT',
                                                '-Ddeseq2.listValues=1.5,-1']),
    'listcontrast_numerator': ('~stage*genotype', ['-Ddeseq2.contrast=list:Intercept']),
    'listcontrast_overlap': ('~stage*genotype', ['-Ddeseq2.contrast=list:Intercept~Intercept']),
    'listcontrast_unknown': ('~stage*genotype', ['-Ddeseq2.contrast=list:nope~Intercept'])}
TABLES = (('general_results.csv', 'gene', 'results', ('baseMean', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj')),
          ('general_dispersions.csv', 'gene', 'dispersions', ('dispGeneEst', 'dispFit', 'dispMAP', 'dispOutlier')),
          ('general_size_factors.csv', 'sample', 'sizeFactors', ('sizeFactors',)))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def squash(text):
    return ' '.join(text.split())


def cell(token, wanted):
    """The Java CSV token against the R word; None when they agree.
    formatC, which produced the reference text convention, prints NA for R's
    NA (R_IsNA: NaN with low word 1954, either payload) and NaN otherwise."""
    if token == 'NA':
        return None if is_r_na(wanted) else 'NA'
    if token == 'NaN':
        return None if is_nan(wanted) and not is_r_na(wanted) else 'NaN'
    if token in ('Inf', '-Inf'):
        expected = float('inf') if token == 'Inf' else float('-inf')
        return None if struct.unpack('>d', wanted)[0] == expected else token
    if token in ('TRUE', 'FALSE'):
        expected = 1.0 if token == 'TRUE' else 0.0
        return None if struct.unpack('>d', wanted)[0] == expected else token
    try:
        value = float(token)
    except ValueError:
        return token
    if struct.pack('>d', value) == wanted:
        return None
    return token


def compare(ref, csv_path, first_column, fields):
    keys = Path(str(ref) + '.rows').read_text(encoding='utf-8').splitlines()
    names = Path(str(ref) + '.cols').read_text(encoding='utf-8').splitlines()
    raw = Path(str(ref) + '.bits').read_bytes()
    if names != list(fields) or not keys or len(raw) != len(keys) * len(fields) * 8:
        raise ValueError('bad reference payload: ' + str(ref))
    with csv_path.open(encoding='utf-8', newline='') as stream:
        data = list(csv.reader(stream, strict=True))
    if not data or data[0] != [first_column, *fields] or any(len(row) != len(fields) + 1 for row in data[1:]):
        raise ValueError('wrong Java schema: ' + str(csv_path))
    if [row[0] for row in data[1:]] != keys:
        raise ValueError('wrong Java row set or order: ' + str(csv_path))
    bad, first = 0, None
    for i, row in enumerate(data[1:]):
        for j, token in enumerate(row[1:]):
            offset = 8 * (i * len(fields) + j)
            wanted = raw[offset:offset + 8]
            actual = cell(token.strip(), wanted)
            if actual is not None:
                bad += 1
                if first is None:
                    first = {'row': keys[i], 'column': fields[j], 'R': wanted.hex(), 'Java': actual}
    return {'rows': len(keys), 'columns': len(fields), 'values': len(raw) // 8, 'different': bad,
            'first': first, 'passed': bad == 0, 'java_sha256': sha(csv_path),
            'r_payload_sha256': hashlib.sha256(raw).hexdigest()}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jar', type=Path, required=True)
    ap.add_argument('--case', required=True, choices=('mid_scale', 'sparse_peaks'))
    ap.add_argument('--data-root', type=Path, default=ROOT)
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    jar = args.jar.resolve(strict=True)
    relative = f'verify/corpus/{args.case}/counts.csv'
    counts = (args.data_root/relative).resolve(strict=True)
    oracle = ROOT/'verify/oracle/general_cli.R'
    lock = ROOT/'verify/config/strict-corpus-lock.json'
    initial = {str(path): digest for path, digest in ((jar, sha(jar)), (counts, sha(counts)),
                                                       (oracle, sha(oracle)), (lock, sha(lock)),
                                                       (Path(__file__).resolve(), sha(Path(__file__).resolve())))}
    if initial[str(counts)] != json.loads(lock.read_bytes())['files'][relative]:
        raise ValueError('input does not match the frozen corpus')
    out = args.out.absolute()
    if os.pathsep in str(jar) or os.pathsep in str(out):
        raise ValueError('JAR and checker paths cannot contain a Java classpath separator')
    out.mkdir()
    reference = out/'ref'
    reference.mkdir()
    env = dict(os.environ, TZ='UTC', LC_ALL='C.UTF-8', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               R_LIBS_USER=os.path.expanduser('~/Rlibs'))
    for key in ('JAVA_TOOL_OPTIONS', 'JDK_JAVA_OPTIONS', 'JDK_JAVAC_OPTIONS', '_JAVA_OPTIONS',
                'CLASSPATH', 'LD_PRELOAD'):
        env.pop(key, None)
    stages = []

    def run(name, cmd):
        if sha(jar) != initial[str(jar)]:
            raise ValueError('candidate JAR changed before ' + name)
        with (out/(name+'.log')).open('xb') as log:
            rc = subprocess.run(cmd, cwd=out, env=env, stdout=log, stderr=subprocess.STDOUT, timeout=3600).returncode
        stages.append({'name': name, 'command': cmd, 'exit_code': rc})
        return rc

    if run('oracle', ['Rscript', '--vanilla', str(oracle), str(counts), str(reference)]):
        raise ValueError('reference run failed: ' + str(out/'oracle.log'))
    if 'GENERAL CLI REFERENCE COMPLETE' not in (out/'oracle.log').read_text(encoding='utf-8', errors='replace'):
        raise ValueError('incomplete reference run')
    inputs = reference
    failures, results = [], {}
    for name, (formula, options) in CASES.items():
        dest = out/name
        cmd = ['java', '-Xmx4g', *[o.format(inp=inputs) for o in options], '-cp', str(jar),
               'org.deseq2.GeneralDesignCLI', str(counts), str(inputs/'sample_info.csv'), formula, str(dest)]
        rc = run(name, cmd)
        error = reference/(name + '.error')
        if error.is_file():
            # S4 wrappers: the payload follows the last "': " of the wrapper
            message = squash(error.read_text(encoding='utf-8').split("': ")[-1])
            if message not in squash((out/(name+'.log')).read_text(encoding='utf-8', errors='replace')):
                failures.append(f'{name}: R refused with "{message}", Java did not')
            results[name] = {'formula': formula, 'options': options, 'exit_code': rc, 'r_refused': message,
                             'tables': {}, 'passed': rc != 0}
            continue
        if rc:
            failures.append(f'{name}: Java exited {rc} where R succeeded')
        tables, passed = {}, True
        for leaf, column, part, fields in TABLES:
            path, ref = dest/leaf, reference/f'{name}-{part}'
            if not ref.with_suffix('.bits').is_file():
                if path.exists():
                    failures.append(f'{name}: {leaf} written although R has no size factors')
                continue
            if not path.is_file():
                failures.append(f'{name}: missing {leaf}')
                continue
            outcome = compare(ref, path, column, fields)
            tables[part] = outcome
            passed &= outcome['passed']
        results[name] = {'formula': formula, 'options': options, 'exit_code': rc, 'r_refused': None,
                         'tables': tables, 'passed': passed and all(t['passed'] for t in tables.values())}
    unchanged = all(sha(Path(p)) == digest for p, digest in initial.items())
    passed = unchanged and not failures and all(r['passed'] for r in results.values())
    report = {'scope': 'R raw doubles vs Java CSV for GeneralDesignCLI (general designs, normalization matrix, weights)',
              'case': args.case, 'jar_sha256': initial[str(jar)], 'inputs': initial, 'unchanged': unchanged,
              'stages': stages, 'results': results, 'failures': failures, 'passed': passed}
    (out/'general_cli.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    values = sum(t['values'] for r in results.values() for t in r['tables'].values())
    different = sum(t['different'] for r in results.values() for t in r['tables'].values())
    refused = sum(r['r_refused'] is not None for r in results.values())
    print(f'GENERAL CLI case={args.case} cases={len(results)} values={values} different={different}'
          f' r_refused={refused} ' + ('PASS' if passed else 'FAIL'))
    return 0 if passed else 1


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, OSError, csv.Error, subprocess.SubprocessError) as exc:
        sys.exit('GENERAL CLI FAIL: ' + str(exc))
