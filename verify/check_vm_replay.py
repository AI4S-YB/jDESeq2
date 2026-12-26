#!/usr/bin/env python3
"""Repeat offline CLI executions with 1/2/4/8 visible processors in JIT and interpreter modes."""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess

spec = importlib.util.spec_from_file_location('offline', Path(__file__).with_name('check_offline_workflow.py'))
offline = importlib.util.module_from_spec(spec)
spec.loader.exec_module(offline)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args = parser.parse_args()
    jar, out = args.jar.resolve(strict=True), args.out.absolute()
    out.mkdir()
    fixture = offline.FIXTURE
    expected = json.loads((fixture/'reference.json').read_bytes())
    initial = offline.digest(jar)
    java = Path(shutil.which('java')).resolve(strict=True)
    env = {k:v for k,v in os.environ.items() if k.upper() in ('SYSTEMROOT','WINDIR','TEMP','TMP','TMPDIR','HOME','USERPROFILE')}
    env.update(PATH=str(java.parent), LANG='C.UTF-8', LC_ALL='C.UTF-8', TZ='UTC')
    files = [fixture/name for name in ('counts.tsv','sample.info','comp.info')]
    hashes = {p:expected['inputs'][p.name] for p in files}
    if any(offline.digest(p) != h for p,h in hashes.items()) or len(expected['files']) != 3:
        raise ValueError('Incomplete fixture or changed inputs')
    rows = []
    for cpu in (1,2,4,8):
        for mode,flags in [('jit',[]),('interpreter',['-Xint'])]:
            for run in (1,2):
                key = f'cpu-{cpu}-{mode}-{run}'
                dest = out/key
                dest.mkdir()
                cmd = [str(java),'-Xmx512m',f'-XX:ActiveProcessorCount={cpu}',
                       '-Ddeseq2.pdf.epoch='+str(expected['pdf_epoch']),'-Duser.language=fr','-Duser.country=FR',
                       *flags,'-jar',str(jar),*map(str,files),'false','false']
                with (out/(key+'.log')).open('xb') as log:
                    subprocess.run(cmd,cwd=dest,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=180,env=env)
                offline.verify(dest,expected['files'])
                if offline.digest(jar) != initial:
                    raise ValueError('Artifact changed during VM replay')
                rows.append({'id':key,'command':cmd,'exit_code':0})
    if any(offline.digest(p) != h for p,h in hashes.items()) or len(rows) != 16:
        raise ValueError('Missing VM run or changed inputs')
    report = {'jar_sha256':initial,'runs':rows,'files':expected['files'],'passed':True,
              'scope':'visible processor count, not proof of parallel numerical kernels'}
    (out/'vm.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print('VM REPLAY PASS launches=16 files=48', initial)


if __name__ == '__main__':
    main()
