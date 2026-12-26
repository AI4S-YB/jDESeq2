#!/usr/bin/env python3
"""Generate GlibcPsiTrig.java using only the pinned Ubuntu glibc 2.35 files.

python3 -I verify/oracle/gen_polygamma_trig.py /usr/src/glibc/glibc-2.35.tar.xz /new/GlibcPsiTrig.java
The first argument may also be an extracted sysdeps/ieee754/dbl-64 directory.
No test values or R outputs are used. Compare the generated file with the checked-in source.
"""
import hashlib
from pathlib import Path
import re
import struct
import sys
import tarfile
import textwrap

SHA256 = {
    's_sin.c': '9aa66cb2c44f976d41c3b14e6daa9708066a6d341fca6d1842b959e4f127905f',
    'usncs.h': 'c78fb520931e863618a60dc28206d5393f884ede9cbaffa3758b8dbc11553ee3',
    'sincostab.c': '1da08546d74c8efd2524c39bd57d26d81fcb7c8f8a920b61ad116fa41bfde218',
    'branred.c': '9d6ffd558a1155a5a42917ae0398c00a80482fbcbc752005fdb79761bf09cacc',
    'branred.h': 'aecb3c4102bbe2d41b31f77dfd7ffbb6f7af41e5747964d7018ffc4d27a23975',
}


def upstream(path):
    if path.is_dir():
        files = {name: (path / name).read_bytes() for name in SHA256}
    else:
        files = {}
        prefix = 'glibc-2.35/sysdeps/ieee754/dbl-64/'
        with tarfile.open(path, 'r|xz') as archive:
            for member in archive:
                name = member.name.removeprefix(prefix)
                if member.name == prefix + name and name in SHA256:
                    if not member.isfile() or member.size > 1_000_000 or name in files:
                        raise ValueError('invalid archive entry: ' + member.name)
                    files[name] = archive.extractfile(member).read()
    for name, expected in SHA256.items():
        if hashlib.sha256(files[name]).hexdigest() != expected:
            raise ValueError('unexpected upstream SHA-256: ' + name)
    return {name: data.decode('utf-8') for name, data in files.items()}


def rows(items, width):
    return '\n'.join('            ' + ', '.join(items[i:i+width]) + ','
                     for i in range(0, len(items), width))


def generate(files):
    blocks = files['sincostab.c'].split('#ifdef BIG_ENDI')[1].split('#else')
    values = []
    for block, endian in zip(blocks, ('>', '<')):
        words = [int(w, 16) for w in re.findall(r'0x[0-9a-fA-F]{8}', block)]
        doubles = struct.unpack(endian + '440d', struct.pack(endian + '880I', *words))
        values.append([v.hex() for v in doubles])
    if values[0] != values[1]:
        raise ValueError('inconsistent upstream endian tables')
    body = files['branred.h'].split('toverp[75] = {')[1].split('}')[0]
    digits = re.findall(r'\b\d+\.0\b', body)
    if len(digits) != 75:
        raise ValueError('incomplete 2/pi expansion')
    template = Path(__file__).with_name('GlibcPsiTrig.java.in').read_text(encoding='utf-8')
    helper = template.replace('@TWO_OVER_PI@', rows(digits, 5)).replace('@SINCOSTAB@', rows(values[0], 4))
    return 'package org.deseq2.math;\n\n' + textwrap.dedent(helper)


if __name__ == '__main__':
    source, output = map(Path, sys.argv[1:])
    content = generate(upstream(source)).encode('utf-8')
    with output.open('xb') as stream:
        stream.write(content)
    print('generated', output, 'SHA-256', hashlib.sha256(content).hexdigest())
