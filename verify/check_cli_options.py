#!/usr/bin/env python3
"""Check rejected option combinations against an actual executable. No model output is allowed.

Two groups, each refused with exit code 1 before any input is read and without
any output file: option values R would refuse, and options the entry point
never reads (unknown, misspelled, wrong case, or read by another entry only).
A positive control in a scratch directory proves that the same executable and
input run when no such option is given.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

DESEQ, GENERAL, THREE, GUI = ('org.deseq2.DESeqAnalysis', 'org.deseq2.GeneralDesignCLI',
                              'org.deseq2.DiffAnalysis', 'org.deseq2.gui.DESeqGUI')
INVALID_VALUE = 'invalid value'
CASES = (('lfcThreshold=-1',), ('altHypothesis=lessAbs',), ('useT=bad',), ('useT.df=1',),
         ('contrast=0,0',), ('contrast=NaN,1',), ('contrast=1',), ('shrink=notreal',),
         ('locfunc=shorth',), ('contrast=0,1','shrink=normal'), ('lfcThreshold=.75','lrt.reduced=1'))
# Flags no entry point reads, with the reason recorded in the report.
UNREAD = (
    (DESEQ, ('-Ddeseq2.addMLE=true', '-Ddeseq2.lfcTreshold=.5'), 'unknown options, two in one run'),
    (DESEQ, ('-Ddeseq2.normMatrix=none.csv',), 'read by GeneralDesignCLI only'),
    (DESEQ, ('-Ddeseq2.pdf.epoch=1',), 'this entry writes no PDF'),
    (DESEQ, ('-Ddeseq2.Shrink=normal',), 'wrong case'),
    (DESEQ, ('-Ddesq2.debug.mckl=1',), 'misspelled option prefix'),
    (GENERAL, ('-Ddeseq2.shrink=apeglm', '-Ddeseq2.vst=fast'), 'read by DESeqAnalysis only'),
    (THREE, ('-Ddeseq2.shrink=ashr',), 'the original script fixes the test'),
    (THREE, ('-Ddeseq2.sizeFactors=poscounts',), 'the original script fixes the test'),
    (GUI, ('-Ddeseq2.shrink=ashr',), 'the wizard runs the original script'),
    (GUI, ('-Ddeseq2.altHypothesis=less',), 'the wizard runs the original script'),
)
HEADLESS = ['-Djava.awt.headless=true']


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def plan(counts):
    """Every run as (entry, flags, arguments, reason); DEST is the scratch output directory."""
    runs = [(DESEQ, ['-Ddeseq2.' + opt for opt in options], [str(counts), 'DEST'], INVALID_VALUE)
            for options in CASES]
    for entry, flags, why in UNREAD:
        if entry == DESEQ:
            runs.append((entry, list(flags), [str(counts), 'DEST'], why))
        elif entry == GENERAL:
            runs.append((entry, list(flags), [str(counts), 'missing-sample-info.csv', '~1', 'DEST'], why))
        elif entry == THREE:
            runs.append((entry, list(flags), [str(counts), 'missing-sample.info', 'missing-comp.info'], why))
        else:
            runs.append((entry, HEADLESS + list(flags), [], why))
    return runs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--data-root',type=Path,default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    source = 'verify/corpus/sparse_peaks/counts.csv'
    counts = (args.data_root/source).resolve(strict=True)
    jar, out = args.jar.resolve(strict=True), args.out.absolute()
    locked = json.loads((Path(__file__).parent/'config/strict-corpus-lock.json').read_bytes())['files']
    if sha(counts) != locked[source] or os.pathsep in str(jar):
        raise ValueError('Changed counts or ambiguous classpath')
    out.mkdir()
    env = os.environ.copy()
    for key in ('JAVA_TOOL_OPTIONS','JDK_JAVA_OPTIONS','_JAVA_OPTIONS','CLASSPATH','LD_PRELOAD'):
        env.pop(key, None)
    with tempfile.TemporaryDirectory() as scratch:
        control = Path(scratch)/'control'
        control.mkdir()
        result = subprocess.run(['java','-Xmx4g','-cp',str(jar),DESEQ,str(counts),str(control)],
                                cwd=scratch,env=env,capture_output=True,timeout=600)
        if result.returncode != 0 or not any(control.iterdir()):
            raise ValueError('Positive control failed: '+str(result.returncode))
    report = {'jar_sha256':sha(jar), 'input_sha256':sha(counts), 'positive_control_outputs':True, 'rejected':[]}
    for i, (entry, flags, arguments, why) in enumerate(plan(counts)):
        dest = out/str(i)
        dest.mkdir()
        command = ['java', *flags, '-cp', str(jar), entry, *[str(dest) if a == 'DEST' else a for a in arguments]]
        result = subprocess.run(command,cwd=dest,env=env,capture_output=True,timeout=90)
        names = [] if why == INVALID_VALUE else [flag.split('=')[0].encode() for flag in flags
                                                 if flag not in HEADLESS]
        if (result.returncode != 1 or b'java.lang.IllegalArgumentException' not in result.stderr
                or (names and b'Unsupported option' not in result.stderr)
                or any(name not in result.stderr for name in names)
                or any(cause in result.stderr for cause in (b'FileNotFoundException', b'NoSuchFileException'))
                or any(dest.iterdir()) or sha(jar) != report['jar_sha256'] or sha(counts) != locked[source]):
            raise ValueError('Option did not fail as expected: '+str(flags)+' '+repr(result.stderr[:300]))
        report['rejected'].append({'flags':flags,'entry':entry,'returncode':result.returncode,
                                   'outputs':0,'why':why})
    (out/'rejected.json').write_bytes(json.dumps(report,indent=2).encode('utf-8'))
    print('CLI OPTIONS PASS rejected=%d files=0'%(len(report['rejected'])),report['jar_sha256'])


if __name__ == '__main__':
    main()
