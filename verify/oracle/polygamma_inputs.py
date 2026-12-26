#!/usr/bin/env python3
"""Create the fixed polygamma corpus in big-endian IEEE binary64 format."""
import math
from pathlib import Path
import random
import struct
import sys


def inputs():
    rng = random.Random(20261213)
    critical = [
        0., 5e-324, sys.float_info.min, 1e-310, 1e-300, 1e-200, 1e-160, 1e-155,
        1e-150, 1e-100, 1e-50, 1e-20, 2.**-53, 1e-10, .125, .25, .5, 1., 1.5,
        2., 3., 4., 5., 7., 8., 9., 10., 11., 12., 15., 22., 100., 1e4, 1e8,
        1e15, 2.**52, 2.**53, 2.**63, 1e50, 1e100, 1e153, 1e154, 1e200, 1e300,
        sys.float_info.max,
    ]
    yield from (math.nan, -math.nan, math.inf, -math.inf)
    for x in critical:
        for v in (math.nextafter(x, -math.inf), x, math.nextafter(x, math.inf)):
            yield from (v, -v)
    for _ in range(50000):
        v = math.ldexp(1 + rng.random(), rng.randint(-1074, 1023))
        yield from (v, -v)
        v = rng.uniform(0, 16)
        yield from (v, -v)
        yield from (rng.uniform(16, 1e8), -rng.uniform(0, 1e8))
        v = rng.randint(1, 10000)
        yield from (math.nextafter(-v, 0.), math.nextafter(-v, -math.inf))


if __name__ == '__main__':
    with Path(sys.argv[1]).open('xb') as stream:
        stream.write(struct.pack('>400274d', *inputs()))
