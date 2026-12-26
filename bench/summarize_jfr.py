#!/usr/bin/env python3
"""Describe a separate JDK 11 profiling run, after checking its actual outputs.

Pass the directory with main.jfr, the events.json written by
`jfr print --json --events <PRINTED_EVENTS> main.jfr`, GNU time -v output and
unmodified four-comparison CSVs, never a cold timing run. No stack traces,
system properties, raw data or possibly sensitive JFR blobs are included in
the compact report. Counts of TLAB events are not object counts.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import statistics

ROOT = Path(__file__).resolve().parents[1]
# The event types events.json must hold; the two summaries give heap and metaspace.
PRINTED_EVENTS = ('jdk.ExecutionSample', 'jdk.GCPhasePause', 'jdk.GarbageCollection', 'jdk.JavaMonitorEnter',
                  'jdk.ObjectAllocationInNewTLAB', 'jdk.ObjectAllocationOutsideTLAB',
                  'jdk.GCHeapSummary', 'jdk.MetaspaceSummary')


def digest(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError('Not a regular file: '+str(path))
    return hashlib.sha256(path.read_bytes()).hexdigest()


def project_frame(event):
    stack = event['values'].get('stackTrace') or {}
    for frame in stack.get('frames', []):
        method = frame['method']
        name = method['type']['name']
        if name.startswith('org/deseq2/'):
            return name.replace('/', '.') + '.' + method['name']
    return '(no project frame)'


def summarize(directory, jar):
    sha = digest(jar)
    if (directory/'jar.sha256').read_text().split()[0] != sha:
        raise ValueError('JFR run belongs to another JAR')
    lock = json.loads((ROOT/'verify/config/strict-corpus-lock.json').read_bytes())['files']
    expected = {k.rsplit('/', 1)[1]: v for k,v in lock.items() if k.startswith('verify/corpus/litchi_real/ref/')}
    actual = {p.name: digest(p) for p in (directory/'output').iterdir()}
    if len(expected) != 12 or actual != expected:
        raise ValueError('Profiling changed the workload outputs')
    resources = (directory/'resources.txt').read_text()
    def number(label):
        hits = re.findall(re.escape(label)+r':\s*([0-9.]+)\s*$', resources, re.M)
        if len(hits) != 1:
            raise ValueError('Missing or ambiguous resource: '+label)
        return float(hits[0])
    if number('Exit status') != 0:
        raise ValueError('Nonzero profiler exit')
    events = json.loads((directory/'events.json').read_bytes())['recording']['events']
    types = Counter(e['type'] for e in events)
    profile = (directory/'jfr-summary.txt').read_text()
    for name in PRINTED_EVENTS:
        counts = re.findall(r'^\s*' + re.escape(name) + r'\s+(\d+)\s+\d+\s*$', profile, re.M)
        if counts != [str(types[name])]:
            raise ValueError('Incomplete JFR event stream: ' + name)
    samples = Counter(project_frame(e) for e in events if e['type']=='jdk.ExecutionSample')
    pauses = [float(e['values']['duration'][2:-1])*1000 for e in events if e['type']=='jdk.GCPhasePause']
    if not samples or not pauses:
        raise ValueError('No samples or GC evidence')
    allocation = Counter()
    for event in events:
        if event['type'] in ('jdk.ObjectAllocationInNewTLAB','jdk.ObjectAllocationOutsideTLAB'):
            v = event['values']
            # Charge refill capacity to the triggering frame only as a sampling proxy.
            allocation[project_frame(event)] += v.get('tlabSize', v['allocationSize'])
    if not allocation:
        raise ValueError('No allocation events')
    # Heap and metaspace are observed at every collection; RSS comes from GNU time.
    heap = [e['values'] for e in events if e['type']=='jdk.GCHeapSummary']
    metaspace = [e['values'] for e in events if e['type']=='jdk.MetaspaceSummary']
    if not heap or not metaspace:
        raise ValueError('No heap or metaspace evidence')
    rss_bytes = int(number('Maximum resident set size (kbytes)')) * 1024
    committed = max(v['heapSpace']['committedSize'] for v in heap)
    meta_committed = max(v['metaspace']['committed'] for v in metaspace)
    memory = {'max_rss_bytes': rss_bytes,
              'heap_used_max_bytes': max(v['heapUsed'] for v in heap),
              'heap_committed_max_bytes': committed,
              'heap_reserved_bytes': max(v['heapSpace']['reservedSize'] for v in heap),
              'metaspace_used_max_bytes': max(v['metaspace']['used'] for v in metaspace),
              'metaspace_committed_max_bytes': meta_committed,
              'native_estimate_bytes': rss_bytes - committed - meta_committed,
              'note': ('native estimate = max RSS minus committed heap and metaspace; it lumps together code cache, '
                       'thread stacks, GC metadata and JVM libraries and may be negative when committed pages were '
                       'never touched; heap use is observed at collections only')}
    return {'jar_sha256':sha, 'recording_sha256':digest(directory/'main.jfr'),
            'scope':'JDK 11 -XX:ActiveProcessorCount=1 SerialGC profile, litchi_real; separate observation, not benchmark timing',
            'output_sha256':actual, 'events':dict(types),
            'user_seconds':number('User time (seconds)'), 'system_seconds':number('System time (seconds)'),
            'max_rss_kib':int(number('Maximum resident set size (kbytes)')),
            'memory_bytes':memory,
            'gc_ms':{'total':sum(pauses), 'median':statistics.median(pauses), 'max':max(pauses)},
            'first_project_frame_samples':dict(samples.most_common(15)),
            'tlab_capacity_plus_outside_bytes_by_trigger_frame_not_exact_allocations':dict(allocation.most_common(15))}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__,
                                     epilog='jfr print --json --events '+','.join(PRINTED_EVENTS)+' main.jfr > events.json')
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--run', type=Path, required=True)
    args = parser.parse_args()
    result = summarize(args.run,args.jar)
    with (args.run/'profile.json').open('x',encoding='utf-8') as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
        stream.write('\n')
    print('PROFILE VERIFIED', result['events'], result['gc_ms'], result['memory_bytes'])
