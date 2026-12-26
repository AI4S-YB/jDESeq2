#!/usr/bin/env python3
"""Record tools for the mixSQP direction oracle corpus (DG01).

Each case is a little-endian record: int32 n, int32 family, double shift,
int32 path / guessSympd / potrfInfo / getrfInfo, double poconRcond /
geconRcond, double[n*n] H (column-major), double[n] y, double[n*n] Bfinal,
double[n] p. The file starts with an int32 case count.

    dgelsd_corpus.py records FILE
    dgelsd_corpus.py setcount FILE N
    dgelsd_corpus.py split SRC OUT_VERIFIED OUT_OPEN PASS_ORIG PASS_EXT

split copies the cases whose 0-based index is listed into OUT_VERIFIED and
every other case into OUT_OPEN, preserving order. PASS_ORIG indexes the first
140 cases (original corpus); PASS_EXT indexes the cases after them (extended
corpus). The extended generator concatenates the two generations before it
knows their total, so setcount rewrites the header.
"""
import os
import struct
import sys

HEADER = struct.Struct('<ii d i i i i d d')


def records(data):
    if len(data) < 4:
        raise ValueError('truncated corpus header')
    (count,) = struct.unpack_from('<i', data, 0)
    if count < 0:
        raise ValueError('negative case count')
    offset, spans = 4, []
    for _ in range(count):
        start = offset
        (n,) = struct.unpack_from('<i', data, offset)
        if n < 1:
            raise ValueError('bad case size')
        offset += HEADER.size + 8 * (2 * n * n + 2 * n)
        if offset > len(data):
            raise ValueError('truncated corpus')
        spans.append((start, offset))
    if offset != len(data):
        raise ValueError('trailing corpus bytes')
    return spans


def write_split(target, count, payload):
    data = bytearray(struct.pack('<i', count))
    data += payload
    if len(records(data)) != count:
        raise ValueError('inconsistent split')
    with open(target + '.tmp', 'wb') as stream:
        stream.write(data)
    os.replace(target + '.tmp', target)


def main():
    usage = [line for line in __doc__.splitlines() if 'dgelsd_corpus.py' in line]
    if len(sys.argv) >= 3 and sys.argv[1] == 'records':
        print(len(records(open(sys.argv[2], 'rb').read())))
    elif len(sys.argv) == 4 and sys.argv[1] == 'setcount':
        data = bytearray(open(sys.argv[2], 'rb').read())
        struct.pack_into('<i', data, 0, int(sys.argv[3]))
        records(data)
        with open(sys.argv[2], 'wb') as stream:
            stream.write(data)
        print('header count set to', sys.argv[3])
    elif len(sys.argv) == 7 and sys.argv[1] == 'split':
        data = open(sys.argv[2], 'rb').read()
        spans = records(data)
        keep = ({int(x) for x in sys.argv[5].split(',') if x}
                | {140 + int(x) for x in sys.argv[6].split(',') if x})
        if not keep <= set(range(len(spans))):
            raise ValueError('pass list outside the corpus')
        verified, open_ = bytearray(), bytearray()
        for index, (start, end) in enumerate(spans):
            (verified if index in keep else open_).extend(data[start:end])
        write_split(sys.argv[3], len(keep), verified)
        write_split(sys.argv[4], len(spans) - len(keep), open_)
        print('verified cases:', len(keep), ' open cases:', len(spans) - len(keep))
    else:
        sys.exit('\n'.join(usage))
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, OSError) as exc:
        sys.exit('DGELSD CORPUS FAIL: ' + str(exc))
