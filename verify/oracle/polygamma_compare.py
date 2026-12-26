#!/usr/bin/env python3
"""Fail closed on stale, incomplete or non-identical big-endian raw streams."""
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import struct
import sys

N = 400274
INPUT = '113159f59e28b0e913f464c89893f5c61aaa90bfe1cc4fb40594eed17beb9185'
REFERENCE = '35a667bb23f6b714b106d4ce0dfc500d557e20d5573c733bdc22ea287fd73f79'
GROUPS = {'positive': 150132, 'negative_fractional': 227000, 'pole': 23136, 'nonfinite': 6}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def compare(inputs, ref, java):
    if len(inputs) != 8*N or len(ref) != 16*N or len(java) != 16*N:
        raise ValueError('wrong length')
    if sha(inputs) != INPUT or sha(ref) != REFERENCE:
        raise ValueError('input or R reference SHA-256 differs from frozen R 4.1.2 run')
    if ref != java:
        i = next(k for k in range(0, len(ref), 8) if ref[k:k+8] != java[k:k+8])
        row, column = divmod(i // 8, 2)
        name = ('digamma', 'trigamma')[column]
        raise ValueError(f'raw mismatch {name} row={row} x={inputs[8*row:8*row+8].hex()} '
                         f'R={ref[i:i+8].hex()} Java={java[i:i+8].hex()}')


def negative_controls(inputs, ref, java):
    flipped = bytearray(java)
    flipped[340*16 + 15] ^= 1  # least significant bit of a finite trigamma result
    for a, b, c, expected in [(inputs, ref, flipped, 'raw mismatch trigamma row=340 '),
                              (inputs[:-8], ref, java, 'wrong length'),
                              (inputs, ref[:-8], java, 'wrong length'),
                              (inputs, ref, java[:-8], 'wrong length')]:
        try:
            compare(a, b, c)
        except ValueError as exc:
            if not str(exc).startswith(expected):
                raise
        else:
            raise RuntimeError('failed negative control: ' + expected)


def group(x):
    if not math.isfinite(x):
        return 'nonfinite'
    if x > 0.0:
        return 'positive'
    return 'pole' if x.is_integer() else 'negative_fractional'


if __name__ == '__main__':
    p, r, j, jar = map(Path, sys.argv[1:])
    inputs, ref, java = (f.read_bytes() for f in (p, r, j))
    compare(inputs, ref, java)
    groups = Counter(group(x) for (x,) in struct.iter_unpack('>d', inputs))
    if groups != GROUPS:
        raise ValueError('unexpected input domain counts')
    negative_controls(inputs, ref, java)
    print(json.dumps({'passed': True, 'jar_sha256': sha(jar.read_bytes()),
                      'input_sha256': sha(inputs), 'r_sha256': sha(ref), 'java_sha256': sha(java),
                      'groups': groups, 'inputs': N, 'values': 2*N, 'mismatches': 0,
                      'single_bit_rejected': True, 'truncations_rejected': 3}, indent=2))
