#!/usr/bin/env python3
"""Fail-closed archive contents check. This does NOT prove zero native load attempts."""
import argparse
import pathlib
import zipfile

REQUIRED = ('org/deseq2/math/X87Sum.class', 'org/deseq2/math/GlibcPow.class',
            'org/deseq2/math/glibc_log_data.bin', 'org/deseq2/analysis/RCompatWriter.class',
            'org/deseq2/analysis/RMaPdf.class', 'org/deseq2/analysis/RWriteTable.class',
            'org/deseq2/analysis/WaldHypothesis.class', 'org/deseq2/analysis/NumericContrast.class',
            'org/deseq2/math/RF.class', 'org/deseq2/math/RStudentT.class', 'org/deseq2/math/RToms708.class',
            'org/deseq2/math/MixSqp.class', 'org/deseq2/math/SmallLeastSquares.class',
            'org/deseq2/math/BidiagonalQr.class', 'org/deseq2/math/GlibcLog2.class',
            'org/deseq2/math/GlibcPsiTrig.class', 'licenses/GPL-3.txt', 'licenses/ludovic-netlib-MIT.txt',
            'org/deseq2/analysis/pdf/Helvetica.afm', 'org/deseq2/analysis/pdf/Helvetica-Bold.afm',
            'org/deseq2/analysis/pdf/MustRead.html', 'org/deseq2/analysis/pdf/ISOLatin1.enc',
            'org/deseq2/analysis/pdf/srgb.flate')


def check(path):
    with zipfile.ZipFile(path) as jar:
        names = [i.filename for i in jar.infolist() if not i.is_dir()]
        if not names or len(names) != len(set(names)):
            raise ValueError('Empty archive or duplicate entries')
        forbidden = [n for n in names if n.lower().endswith(('.so', '.dll', '.dylib', '.jnilib'))
                     or '.so.' in n.lower()
                     or n.startswith(('org/deseq2/Debug', 'org/deseq2/Test', 'org/deseq2/Trace',
                                      'org/deseq2/util/PlatformNativeLoader'))
                     or (n.startswith(('dev/ludovic/netlib/', 'org/netlib/', 'com/github/fommil/netlib/'))
                         and any(t in n.rsplit('/', 1)[-1] for t in ('InstanceBuilder', 'JNI', 'Native')))]
        if forbidden:
            raise ValueError('Forbidden archive entries: ' + ', '.join(forbidden))
        for name in REQUIRED:
            if name not in names or not jar.read(name):
                raise ValueError('Missing or empty required entry: ' + name)
        bad = jar.testzip()
        if bad:
            raise ValueError('Corrupt archive entry: ' + bad)
    print('ARTIFACT CONTENTS PASS (native payload absent; runtime loading not assessed)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('jar', type=pathlib.Path)
    check(parser.parse_args().jar)
