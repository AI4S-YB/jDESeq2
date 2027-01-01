#!/usr/bin/env python3
"""Regenerate only the glibc 2.35 data in a copy of GlibcPow.java.

The versioned Java template is the sole implementation of the pow algorithm.
Both outputs must be new files; the template and C sources are read-only.
"""
import argparse
from contextlib import ExitStack
import hashlib
import json
from pathlib import Path
import re
import struct

# Extracted from Ubuntu 22.04 glibc-source 2.35-0ubuntu3.20.
SOURCE_PACKAGE = '2.35-0ubuntu3.20'
LOG_NAME = 'e_pow_log_data.c'
EXP_NAME = 'e_exp_data.c'
SOURCE_HASHES = {
    LOG_NAME: '5884142b12a6420696af4e4f148066d4b77df486a5d65b352c4e9aa770e2af19',
    EXP_NAME: 'b66a754f50e1bd6cd628561e8c7924e15ababba07ffe4a6a3e6c2459c8bd2c49',
}
N = 128
HEX_FLOAT = r'-?0x[0-9a-fA-F.]+p[+-]?\d+'
JAVA_DOUBLE = r'Double\.longBitsToDouble\(0x[0-9a-fA-F]{16}L\)'
LOG_COLUMNS = ('TAB_INVC', 'TAB_LOGC', 'TAB_LOGCTAIL')
FINAL_FMA = '        double lo = Math.fma(ar3, poly, lo1 + lo2 + lo3 + lo4);'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_source(root, name):
    path = root / name
    if not path.is_file() or path.is_symlink():
        raise ValueError(f'missing regular source: {path}')
    data = path.read_bytes()
    observed = sha(data)
    if observed != SOURCE_HASHES[name]:
        raise ValueError(f'unexpected {name} SHA-256: {observed}')
    return data.decode('utf-8')


def one(pattern, text, label):
    matches = list(re.finditer(pattern, text))
    if len(matches) != 1:
        raise ValueError(f'{label}: expected one match, got {len(matches)}')
    return matches[0]


def rows(lines, pattern, count, label):
    if len(lines) != count:
        raise ValueError(f'{label}: expected {count} rows, got {len(lines)}')
    result = []
    for line in lines:
        match = re.fullmatch(pattern, line)
        if match is None:
            raise ValueError(f'{label}: unexpected row: {line!r}')
        result.append(match.groups())
    return result


def c_block(text, name, condition):
    pattern = rf'(?ms)^\.{name} = \{{\n#if {re.escape(condition)}\n(.*?)^#endif\n\}},$'
    return [line.strip() for line in one(pattern, text, name).group(1).splitlines() if line.strip()]


def c_scalar(text, name, scale=''):
    match = one(rf'(?m)^\.{name} = ({HEX_FLOAT}){re.escape(scale)},$', text, name)
    return float.fromhex(match.group(1))


def parse_data(log_src, exp_src):
    def uncomment(text):
        return re.sub(r'/\*.*?\*/|//[^\n]*', '', text, flags=re.S)

    log_src, exp_src = uncomment(log_src), uncomment(exp_src)
    lp = rows(c_block(log_src, 'poly', 'N == 128 && POW_LOG_POLY_ORDER == 8'),
              rf'({HEX_FLOAT})(?: \* (-?\d+))?,', 7, 'log polynomial')
    log_poly = [float.fromhex(value) * (int(scale) if scale else 1) for value, scale in lp]
    ep = rows(c_block(exp_src, 'poly', 'N == 128 && EXP_POLY_ORDER == 5'),
              rf'({HEX_FLOAT}),', 4, 'exp polynomial')
    scalars = {
        'LN2HI': c_scalar(log_src, 'ln2hi'), 'LN2LO': c_scalar(log_src, 'ln2lo'),
        'INVLN2N': c_scalar(exp_src, 'invln2N', ' * N') * N,
        'NEGLN2HIN': c_scalar(exp_src, 'negln2hiN'), 'NEGLN2LON': c_scalar(exp_src, 'negln2loN'),
        'SHIFT': c_scalar(exp_src, 'shift'),
        **{f'C{i}': float.fromhex(value) for i, (value,) in enumerate(ep, 2)},
    }
    log_block = c_block(log_src, 'tab', 'N == 128')
    if not log_block or log_block[0] != '#define A(a,b,c) {a,0,b,c},':
        raise ValueError('unexpected pow log table macro')
    log_table = rows(log_block[1:], rf'A\(({HEX_FLOAT}),\s*({HEX_FLOAT}),\s*({HEX_FLOAT})\)', N, 'log table')
    exp_table = rows(c_block(exp_src, 'tab', 'N == 128'),
                     r'0x([0-9a-fA-F]{1,16}),\s*0x([0-9a-fA-F]{1,16}),', N, 'exp table pairs')
    return scalars, log_poly, log_table, exp_table


def double_literal(value):
    bits = struct.unpack('>Q', struct.pack('>d', value))[0]
    return f'Double.longBitsToDouble(0x{bits:016x}L)'


def replace_group(text, pattern, value, label):
    match = one(pattern, text, label)
    return text[:match.start(1)] + value + text[match.end(1):]


def validate_template(text):
    if '\r' in text:
        raise ValueError('expected an LF GlibcPow template')
    if 'logTailOut' in text or re.search(r'(?m)^\s*double p = ar3\s*\*', text):
        raise ValueError('stale GlibcPow algorithm in template')
    for declaration in (
            '    private static final int POW_LOG_TABLE_BITS = 7;',
            '    private static final int EXP_TABLE_BITS = 7;',
            *(f'    private static final double[] {name} = new double[128];' for name in LOG_COLUMNS),
            '    private static final double[] EXP_TAIL = new double[256];',
            '    private static final long[] EXP_SBITS = new long[256];',
            '    private static double logInline(long ix, double[] tailOut) {',
            FINAL_FMA):
        one(r'(?m)^' + re.escape(declaration) + r'$', text, declaration.strip())
    for marker in ('Long.remainderUnsigned(ki, N_EXP)', 'EXP_SBITS[(int) idx + 1]'):
        one(re.escape(marker), text, marker)


def regenerate(template, scalars, log_poly, log_table, exp_table):
    validate_template(template)
    text = template
    for name, value in scalars.items():
        pattern = rf'(?m)^    private static final double {name} = ([^;\n]+);$'
        match = one(pattern, text, name)
        if not re.fullmatch(JAVA_DOUBLE, match.group(1)):
            raise ValueError(f'unexpected template constant: {name}')
        text = text[:match.start(1)] + double_literal(value) + text[match.end(1):]

    poly_block = r'(?ms)^    private static final double\[\] APOLY = new double\[\] \{\n(.*?)^    \};$'
    old_poly = one(poly_block, text, 'APOLY').group(1).splitlines()
    rows(old_poly, rf'            {JAVA_DOUBLE},', len(log_poly), 'APOLY template')
    text = replace_group(text, poly_block, ''.join(f'            {double_literal(v)},\n' for v in log_poly), 'APOLY')

    static_block = r'(?ms)^    static \{\n(.*?)^    \}$'
    old_rows = one(static_block, text, 'static table block').group(1).splitlines()
    if len(old_rows) != 2 * N:
        raise ValueError(f'static table block: expected {2*N} rows, got {len(old_rows)}')
    table = []
    for i, values in enumerate(log_table):
        keys = [f'{name}[{i}] = ' for name in LOG_COLUMNS]
        pattern = '        ' + ' '.join(re.escape(key) + JAVA_DOUBLE + ';' for key in keys)
        if not re.fullmatch(pattern, old_rows[i]):
            raise ValueError(f'unexpected log-table template row {i}')
        table.append('        ' + ' '.join(key + double_literal(float.fromhex(v)) + ';' for key, v in zip(keys, values)))
    for i, (tail, sbits) in enumerate(exp_table):
        tail_key, sbits_key = f'EXP_TAIL[{2*i}] = ', f'EXP_SBITS[{2*i+1}] = '
        pattern = '        ' + re.escape(tail_key) + JAVA_DOUBLE + r'; ' + re.escape(sbits_key) + r'0x[0-9a-fA-F]{16}L;'
        if not re.fullmatch(pattern, old_rows[N+i]):
            raise ValueError(f'unexpected exp-table template row {i}')
        table.append(f'        {tail_key}Double.longBitsToDouble(0x{int(tail,16):016x}L); {sbits_key}0x{int(sbits,16):016x}L;')
    return replace_group(text, static_block, '\n'.join(table) + '\n', 'static table block')


def preflight_outputs(targets):
    if len({path.resolve() for path in targets}) != len(targets):
        raise ValueError('output and manifest must be distinct')
    for path in targets:
        if path.exists() or path.is_symlink():
            raise ValueError(f'output already exists: {path}')
        if not path.parent.is_dir():
            raise ValueError(f'output parent does not exist: {path.parent}')


def write_new(payloads):
    # Open every target exclusively before writing. Roll back only files this
    # invocation created if a later open or write fails.
    created = []
    try:
        with ExitStack() as stack:
            streams = []
            for path, data in payloads:
                stream = stack.enter_context(path.open('xb'))
                created.append(path)
                streams.append((stream, data))
            for stream, data in streams:
                stream.write(data)
    except OSError:
        for path in reversed(created):
            path.unlink(missing_ok=True)
        raise


def generate(source_dir, template_path, output_path, manifest_path=None):
    preflight_outputs([output_path] if manifest_path is None else [output_path, manifest_path])
    if not template_path.is_file() or template_path.is_symlink():
        raise ValueError(f'missing regular template: {template_path}')
    log_src, exp_src = (read_source(source_dir, name) for name in (LOG_NAME, EXP_NAME))
    template = template_path.read_bytes()
    scalars, log_poly, log_table, exp_table = parse_data(log_src, exp_src)
    output = regenerate(template.decode('utf-8'), scalars, log_poly, log_table, exp_table).encode('utf-8')
    payloads = [(output_path, output)]
    if manifest_path is not None:
        manifest = {
            'schema': 1, 'glibc': '2.35', 'source_package': SOURCE_PACKAGE,
            'source': SOURCE_HASHES, 'generator': sha(Path(__file__).read_bytes()),
            'template': sha(template), 'output': sha(output),
            'counts': {'log_table': len(log_table), 'exp_interleaved': 2*len(exp_table),
                       'log_poly': len(log_poly), 'exp_poly': 4},
        }
        payloads.append((manifest_path, (json.dumps(manifest, indent=2, sort_keys=True) + '\n').encode('utf-8')))
    write_new(payloads)
    print('GLIBC POW GENERATED:', output_path, sha(output))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir', type=Path, required=True, help='pinned glibc sysdeps/ieee754/dbl-64 data files')
    parser.add_argument('--template', type=Path, required=True, help='current, read-only GlibcPow.java')
    parser.add_argument('--output', type=Path, required=True, help='new Java file in an existing directory')
    parser.add_argument('--manifest', type=Path, help='optional new JSON provenance file')
    args = parser.parse_args()
    try:
        generate(args.source_dir, args.template, args.output, args.manifest)
    except (OSError, ValueError) as error:
        parser.exit(1, f'GlibcPow generation failed: {error}\n')


if __name__ == '__main__':
    main()
