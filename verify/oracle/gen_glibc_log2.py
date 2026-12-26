#!/usr/bin/env python3
"""Emit glibc 2.35 non-FMA log2 with a pinned upstream data source. Never overwrite Java files."""
import argparse
import hashlib
from pathlib import Path
import re

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('data', type=Path, help='glibc 2.35 sysdeps/ieee754/dbl-64/e_log2_data.c')
ap.add_argument('output', type=Path)
args = ap.parse_args()
content = args.data.read_bytes()
if hashlib.sha256(content).hexdigest() != '810cc80d3a2ecfb39f0af92a2cb3856fb68ea1b407093872c464975cd52c0cd1':
    raise ValueError('expected frozen glibc 2.35 e_log2_data.c')
source = re.sub(r'//[^\n]*|/\*.*?\*/', '', content.decode(), flags=re.S)

def values(name, count):
    section = source.split('.'+name+' = {',1)[1].split('#',1)[1].split('}',1)[0] if name.startswith('poly') else source.split('.'+name+' = {',1)[1].split('#',2)[1]
    v = re.findall(r'-?0x[\da-fA-F.]+p[+-]?\d+', section)
    if len(v) != count: raise ValueError((name, len(v), count))
    return v

head = '''package org.deseq2.math;

/**
 * glibc 2.35 sysdeps/ieee754/dbl-64/e_log2.c and e_log2_data.c.
 * Copyright (C) 2018-2022 Free Software Foundation, Inc., LGPL-2.1-or-later.
 * No warranty. Regenerate with verify/oracle/gen_glibc_log2.py.
 * The reference's log2@@GLIBC_2.29 does not dispatch through the FMA log path.
 */
public strictfp final class GlibcLog2 {
    private GlibcLog2() {}

    private static final double HI = 0x1.7154765200000p+0;
    private static final double LO = 0x1.705fc2eefa200p-33;
    private static final long OFF = 0x3fe6000000000000L;
'''
for name, target, size in [('poly1','B',10), ('poly','A',6), ('tab','TABLE',128), ('tab2','SPLIT',128)]:
    v = values(name, size)
    head += '    private static final double[] ' + target + ' = {\n'
    for i in range(0,len(v),4): head += '        '+', '.join(v[i:i+4])+',\n'
    head += '    };\n'
body = '''
    public static double log2(double x) {
        if (x == 0) return Double.NEGATIVE_INFINITY;
        if (x < 0) return Double.NaN;
        // R's two-argument log wrapper distinguishes NA from other NaNs.
        if (Double.isNaN(x)) return RDpq.isNA(x) ? RDpq.NA_REAL : Double.NaN;
        if (Double.isInfinite(x)) return x;
        if (x >= 1 - 0x1.5b51p-5 && x < 1 + 0x1.6ab2p-5) {
            if (x == 1) return 0;
            double r = x - 1;
            double rhi = Double.longBitsToDouble(Double.doubleToRawLongBits(r) & 0xffffffff00000000L);
            double hi = rhi * HI, lo = (r - rhi) * HI + r * LO;
            double r2 = r * r, r4 = r2 * r2;
            double p = r2 * (B[0] + r * B[1]);
            double y = hi + p;
            lo += hi - y + p;
            lo += r4 * (B[2] + r * B[3] + r2 * (B[4] + r * B[5])
                    + r4 * (B[6] + r * B[7] + r2 * (B[8] + r * B[9])));
            return y + lo;
        }
        long bits = Double.doubleToRawLongBits(x);
        if (x < Double.MIN_NORMAL) bits = Double.doubleToRawLongBits(x * 0x1p52) - (52L << 52);
        long tmp = bits - OFF;
        int i = (int) ((tmp >>> 46) & 63) * 2;
        int k = (int) (tmp >> 52);
        double z = Double.longBitsToDouble(bits - (tmp & 0xfff0000000000000L));
        double r = (z - SPLIT[i] - SPLIT[i + 1]) * TABLE[i];
        double rhi = Double.longBitsToDouble(Double.doubleToRawLongBits(r) & 0xffffffff00000000L);
        double t1 = rhi * HI, t2 = (r - rhi) * HI + r * LO;
        double t3 = k + TABLE[i + 1];
        double hi = t3 + t1, lo = t3 - hi + t1 + t2;
        double r2 = r * r, r4 = r2 * r2;
        double p = A[0] + r * A[1] + r2 * (A[2] + r * A[3]) + r4 * (A[4] + r * A[5]);
        return lo + r2 * p + hi;
    }
}
'''
with args.output.open('x', encoding='utf-8', newline='\n') as f:
    f.write(head+body)
print('GlibcLog2', hashlib.sha256(args.output.read_bytes()).hexdigest())
