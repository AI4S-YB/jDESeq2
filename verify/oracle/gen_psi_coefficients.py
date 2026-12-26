"""Regenerate only the reduction constants used by RToms708.psiTrigRatio.

Use WSL python3 -IB. No oracle data or installed libm binaries are read here.
Inputs: glibc 2.35 sysdeps/ieee754/dbl-64, IBM Accurate Mathematical Library,
written by International Business Machines Corp. Copyright (C) 2001-2022
Free Software Foundation, Inc.; s_sincos.c (C) 1997-2022 FSF. LGPL-2.1-or-later.
Distributed WITHOUT ANY WARRANTY. See https://www.gnu.org/licenses/.
"""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import struct
import tarfile

DIGEST = {
    's_sin.c': '9aa66cb2c44f976d41c3b14e6daa9708066a6d341fca6d1842b959e4f127905f',
    's_sincos.c': 'b729c2dd7ae2cfeab8295054bc289f2ca02f09929c1e5ed0ac5c3d2bea9d173c',
    'usncs.h': 'c78fb520931e863618a60dc28206d5393f884ede9cbaffa3758b8dbc11553ee3',
    'sincostab.c': '1da08546d74c8efd2524c39bd57d26d81fcb7c8f8a920b61ad116fa41bfde218',
}
PREFIX = 'glibc-2.35/sysdeps/ieee754/dbl-64/'
JAVA = Path(__file__).resolve().parents[2] / 'src/main/java/org/deseq2/math/RToms708.java'

def checked_sources(archive):
    if sha256(archive.read_bytes()).hexdigest() != '3aee33cd079c9a19f9ae9ac7c515c3f6cb8cc0ec2a7b3b9645e5ba455e4c7b92':
        raise RuntimeError('unexpected glibc archive digest')
    sources = {}
    with tarfile.open(archive, mode='r|xz') as tar:
        for m in tar:
            if not m.name.startswith(PREFIX) or m.name[len(PREFIX):] not in DIGEST:
                continue
            name = m.name[len(PREFIX):]
            if not m.isfile() or name in sources:
                raise RuntimeError('bad archive member ' + name)
            source = tar.extractfile(m).read()
            if sha256(source).hexdigest() != DIGEST[name]:
                raise RuntimeError('unexpected SHA256 for ' + name)
            sources[name] = source.decode('utf8')
            print(DIGEST[name], m.name)
    if sources.keys() != DIGEST.keys():
        raise RuntimeError('missing glibc source file')
    return sources

def raw_words(block, order):
    words = [int(s,16) for s in re.findall(r'0x[0-9a-fA-F]{8}',block)]
    return struct.unpack(order+'440Q', struct.pack(order+'880I',*words))

def write_constants(archive, target):
    src = checked_sources(archive)['sincostab.c']
    be,le = src.split('#else')
    bits = raw_words(be, '>')
    if bits != raw_words(le, '<'):
        raise RuntimeError('big- and little-endian encodings disagree')
    # In psi after quadrant reduction: z in [0, pi/4], round(128*z) in [0, 101].
    values = struct.unpack('>408d', struct.pack('>408Q', *bits[:408]))
    code = ',\n'.join('            ' + ', '.join(v.hex() for v in values[i:i+4])
                      for i in range(0, len(values),4))
    origin = JAVA.read_text(encoding='utf-8')
    marker = '    private static final double[] PSI_TRIG = {\n'
    if origin.count(marker) != 1:
        raise RuntimeError('missing or duplicate coefficient block')
    start = origin.index(marker) + len(marker)
    end = origin.index('    };', start)
    output = origin[:start] + code + '\n' + origin[end:]
    if target is None:
        if output != origin:
            raise RuntimeError('regenerate reduction constants')
    else:
        with target.open('x', encoding='utf-8', newline='\n') as f:
            f.write(output)
    print('psi reduction: 102 groups of 4; binary64 SHA-256 (big endian):',
          sha256(struct.pack('>408Q',*bits[:408])).hexdigest())

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='locked glibc-2.35.tar.xz')
    parser.add_argument('--out', type=Path, help='new Java source; omit to verify only')
    args = parser.parse_args()
    write_constants(args.archive, args.out)
