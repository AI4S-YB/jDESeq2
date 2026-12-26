#!/usr/bin/env python3
"""Judge measured benchmark reports against the confirmed performance thresholds.

Usage: python3 -IB bench/evaluate_performance.py THRESHOLDS_JSON --jar-sha256 SHA
           --bench DIR --warm DIR [--out NEW_JSON]

THRESHOLDS_JSON (verify/config/performance-thresholds.json) names every timed
scenario. DIR holds one summary.json per scenario, copied unchanged from the
runners (bench/run_fair_benchmark.py or run_original_benchmark.py), and WARM DIR
one per warm-core scenario (bench/run_warm_core.py). Every criterion of
section 2.5 of the plan is evaluated on the reports of ONE JAR; a missing,
failed or short report leaves the sign-off false and names the reason. Nothing
is measured here: the numbers come from the runners, this module compares.
"""
import argparse
import json
import math
from pathlib import Path

THREAD_VARIABLES = ("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "RCPP_PARALLEL_NUM_THREADS")


def ratio(stats, metric, stat):
    value = stats[metric]['Java_over_R'][stat]
    return value if isinstance(value, (int, float)) else None


def checked(report, jar_sha):
    """Why a report may not enter the judgement: every pair must have run and matched byte for byte."""
    problems = []
    if report.get('status') != 'passed':
        problems.append('status ' + str(report.get('status')))
    if report.get('validation_only'):
        problems.append('validation-only run')
    if (report.get('strict_binding') or {}).get('jar_sha256') != jar_sha:
        problems.append('not bound to the judged JAR')
    pairs = report.get('pairs') or []
    if not pairs:
        problems.append('no pairs')
    resident = 'cpu' in report   # the resident runner keeps one process per side and records how it exited
    for pair in pairs:
        label = str(pair.get('pair_id', pair.get('index', 'pair')))
        if not (pair.get('byte_check') or {}).get('passed'):
            problems.append(label + ': outputs differ from the reference')
        if pair.get('phase') == 'measured' and not resident and not pair.get('admitted'):
            problems.append(label + ': measured pair not admitted')
        for side, run in (pair.get('runs') or {}).items():
            failed = (report.get('exits') or {}).get(side) != 0 if resident else not run.get('process_ok')
            if failed:
                problems.append(label + ': ' + side + ' process failed')
    return problems


def controls(report):
    """Affinity, threads, address-space ceiling, JVM options and host load of either runner's report."""
    if 'cpu' in report:   # bench/run_warm_core.py
        command = (report.get('commands') or {}).get('Java', [])
        return {'cpus': [report['cpu']] if report.get('cpu') is not None else None,
                'threads': 1 if all((report.get('environment') or {}).get(name) == '1' for name in THREAD_VARIABLES)
                else None,
                'rlimit_as_bytes': report.get('rlimit_as'), 'host_load': report.get('host_load'),
                'jvm_options': [arg for arg in command if arg.startswith(('-Xm', '-XX:'))]}
    if 'environment' in report:
        env = report['environment']
        return {'cpus': env.get('affinity'), 'threads': env.get('numerical_threads'),
                'rlimit_as_bytes': env.get('rlimit_as_bytes'), 'jvm_options': env.get('jvm_options'),
                'host_load': env.get('host_load')}
    ctrl = report.get('controls') or {}
    threads = all((ctrl.get('environment') or {}).get(name) == '1' for name in THREAD_VARIABLES)
    command = next((pair['runs']['Java'].get('command', []) for pair in report.get('pairs', [])
                    if 'Java' in pair.get('runs', [])), [])
    return {'cpus': [ctrl['cpu']] if ctrl.get('cpu') is not None else None, 'threads': 1 if threads else None,
            'rlimit_as_bytes': ctrl.get('rlimit_as'),
            'jvm_options': [arg for arg in command if arg.startswith(('-Xm', '-XX:'))],
            'host_load': ctrl.get('host_load')}


def samples(report):
    if 'requested' in report:
        return report['requested'].get('warmup_pairs'), report['requested'].get('measured_pairs')
    phases = [pair.get('phase') for pair in report.get('pairs', [])]
    return phases.count('warmup'), phases.count('measured')


def reported(report, metrics):
    """Limits, JVM options, outlier lists and host load that either runner's report must carry."""
    ctrl = controls(report)
    stats = report.get('statistics') or {}
    return {'rlimit_as_bytes': ctrl['rlimit_as_bytes'], 'jvm_options': ctrl['jvm_options'],
            'gc_pauses_or_outliers_listed': all('tukey_outlier_pairs' in stats.get(metric, {}).get(side, {})
                                                for metric in metrics for side in ('R', 'Java')),
            'host_load_recorded': bool((ctrl['host_load'] or {}).get('start')) and bool((ctrl['host_load'] or {}).get('end'))}


def evaluate(thresholds, jar_sha, reports, warm, profile=None):
    scenarios = thresholds['scenarios']
    resident_cases = thresholds['warm_core_scenarios']
    reports = {name: reports[name] for name in scenarios if name in reports}   # cold end-to-end scenarios
    warm = {name: warm[name] for name in resident_cases if name in warm}       # keyed by case name
    criteria, numbers = {}, {}
    missing = sorted(set(scenarios) - set(reports))
    warm_missing = sorted(set(resident_cases) - set(warm))

    # 1. Correctness first: only runs bound to this JAR whose outputs matched enter the judgement.
    bad = {name: why for name, why in ((name, checked(report, jar_sha)) for name, report in reports.items()) if why}
    bad_warm = {name: why for name, why in ((name, checked(report, jar_sha)) for name, report in warm.items()) if why}
    criteria['correctness_first'] = {
        'passed': not missing and not bad and not warm_missing and not bad_warm,
        'missing_reports': missing, 'unusable_reports': bad,
        'missing_resident_reports': warm_missing, 'unusable_resident_reports': bad_warm,
        'detail': 'every timed pair of every scenario, cold and resident, bound to this JAR and byte-equal to the R reference'}

    # 2. End-to-end median and p95 ratio of each scenario, judged on its own.
    per, ok = {}, not missing and not bad
    for name in scenarios:
        if name in missing or name in bad:
            continue
        stats = reports[name]['statistics']
        row = {'profile': reports[name].get('workload', {}).get('profile', 'original three-file workflow'),
               'elapsed_ratio_median': ratio(stats, 'elapsed_seconds', 'median'),
               'elapsed_ratio_p95': ratio(stats, 'elapsed_seconds', 'p95'),
               'rss_ratio_median': ratio(stats, 'peak_rss_kib', 'median'),
               'R_median_seconds': stats['elapsed_seconds']['R']['median'],
               'Java_median_seconds': stats['elapsed_seconds']['Java']['median']}
        numbers[name] = row
        row_ok = all(isinstance(row[key], (int, float)) for key in (
            'elapsed_ratio_median', 'elapsed_ratio_p95')) and (
            row['elapsed_ratio_median'] <= thresholds['end_to_end']['median_ratio_max'] and
            row['elapsed_ratio_p95'] <= thresholds['end_to_end']['p95_ratio_max'])
        per[name] = row_ok
        ok = ok and row_ok
    criteria['end_to_end_ratio'] = {'passed': ok, 'per_scenario': per, 'thresholds': thresholds['end_to_end']}

    # 3. Geometric mean over the scenarios; a scenario failing above is never averaged away.
    ratios = [row['elapsed_ratio_median'] for row in numbers.values()
              if isinstance(row['elapsed_ratio_median'], (int, float)) and row['elapsed_ratio_median'] > 0]
    mean = math.exp(sum(math.log(r) for r in ratios) / len(ratios)) if len(ratios) == len(scenarios) else None
    criteria['geometric_mean'] = {'passed': mean is not None and mean <= thresholds['geometric_mean_ratio_max']
                                  and criteria['end_to_end_ratio']['passed'],
                                  'value': mean, 'max': thresholds['geometric_mean_ratio_max']}

    # 4. Peak RSS ratio of the cold processes, with heap, metaspace, native, GC and allocation reported beside it.
    rss_ok = criteria['end_to_end_ratio']['passed']
    for name in scenarios:
        if name in numbers:
            rss_ok = rss_ok and isinstance(numbers[name]['rss_ratio_median'], (int, float)) and (
                numbers[name]['rss_ratio_median'] <= thresholds['peak_rss']['median_ratio_max'])
    reporting = {name: reported(report, ('elapsed_seconds', 'peak_rss_kib')) for name, report in reports.items()}
    # The resident runner measures no process peak; its limits, options, outliers and host load are still required.
    reporting.update({'warm-' + name: reported(report, ('fit', 'write', 'fit_plus_write'))
                      for name, report in warm.items()})
    profile = profile or {}
    memory = profile.get('memory_bytes') or {}
    profile_ok = all(key in memory for key in (
        'max_rss_bytes', 'heap_used_max_bytes', 'heap_committed_max_bytes', 'metaspace_used_max_bytes',
        'native_estimate_bytes')) and bool(profile.get('gc_ms')) and bool(
        profile.get('tlab_capacity_plus_outside_bytes_by_trigger_frame_not_exact_allocations'))
    reporting['jvm_profile'] = {'present': profile_ok,
                                'memory_bytes': profile.get('memory_bytes'),
                                'gc_ms': profile.get('gc_ms')}
    criteria['peak_rss_and_reporting'] = {
        'passed': rss_ok and profile_ok and not warm_missing and all(v['rlimit_as_bytes'] and v['jvm_options']
                                                and v['gc_pauses_or_outliers_listed'] and v['host_load_recorded']
                                                for v in reporting.values() if isinstance(v, dict) and 'rlimit_as_bytes' in v),
        'threshold': thresholds['peak_rss'], 'per_scenario': reporting}

    # 5. One pinned CPU and one numerical thread on both sides, cold and resident alike; reported apart.
    single = {}
    for key, report in {**reports, **{'warm-' + name: item for name, item in warm.items()}}.items():
        ctrl = controls(report)
        single[key] = {'cpus': ctrl['cpus'], 'numerical_threads': ctrl['threads']}
    warm_ok = all(set(warm[name].get('statistics') or {}) >= {'fit', 'write', 'fit_plus_write'}
                  and warm[name].get('status') == 'passed' for name in warm)
    criteria['single_core_cold_and_warm'] = {
        'passed': criteria['end_to_end_ratio']['passed'] and not warm_missing and warm_ok and all(
            v['cpus'] and len(v['cpus']) == 1 and v['numerical_threads'] == 1 for v in single.values()),
        'per_scenario': single, 'warm_core': {name: (warm.get(name) or {}).get('statistics') for name in
                                              resident_cases},
        'multi_core': 'not applicable: neither side uses more than one thread for these workloads '
                      '(identical thread environment recorded for every pair)'}

    # 6. At least five warm-up and twenty measured pairs, confidence intervals, outliers, host load, raw pairs.
    counts, records_ok = {}, not missing and not bad and not warm_missing and not bad_warm
    for key, report in {**reports, **{'warm-' + name: item for name, item in warm.items()}}.items():
        warmups, measured = samples(report)
        stats = report.get('statistics') or {}
        resident = 'cpu' in report
        runs = [run for pair in report.get('pairs', []) for run in pair.get('runs', {}).values()]
        raw = bool(runs) and all((set(run) == {'fit', 'write'} and all(isinstance(v, (int, float)) and v > 0
                                               for v in run.values())) if resident else 'metrics' in run for run in runs)
        counts[key] = {'warmup_pairs': warmups, 'measured_pairs': measured,
                       'raw_pair_records': len(report.get('pairs', [])), 'all_runs_timed': raw,
                       'confidence_intervals': 'ci' in stats and 'Java_over_R' in stats.get(
                           'fit_plus_write' if resident else 'elapsed_seconds', {}),
                       'outliers': 'outliers' in stats}
        records_ok = records_ok and raw and 'ci' in stats and 'outliers' in stats and (
            warmups >= thresholds['samples']['warmup_pairs_min'] and measured >= thresholds['samples']['measured_pairs_min'])
    criteria['samples_and_records'] = {'passed': records_ok, 'thresholds': thresholds['samples'], 'per_scenario': counts}

    return {'jar_sha256': jar_sha, 'thresholds_source': thresholds['source'],
            'confirmation': thresholds['confirmation'], 'scenarios': numbers,
            'criteria': {name: {'passed': c['passed']} for name, c in criteria.items()},
            'detail': criteria, 'not_timed': thresholds.get('not_timed', []),
            'scope': 'cold process pairs and warm core of the listed scenarios, R and Java alternating on one pinned '
                     'CPU of one shared host; not product timing on other platforms',
            'passed': all(c['passed'] for c in criteria.values())}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('thresholds', type=Path)
    parser.add_argument('--jar-sha256', required=True)
    parser.add_argument('--bench', type=Path, required=True)
    parser.add_argument('--warm', type=Path, required=True)
    parser.add_argument('--profile', type=Path, help='profile.json of bench/summarize_jfr.py')
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    thresholds = json.loads(args.thresholds.read_bytes())
    reports = {name: json.loads((args.bench / (name + '.json')).read_bytes()) for name in thresholds['scenarios']
               if (args.bench / (name + '.json')).is_file()}
    warm = {name: json.loads((args.warm / (name + '.json')).read_bytes())
            for name in thresholds['warm_core_scenarios'] if (args.warm / (name + '.json')).is_file()}
    if args.profile:
        profile = json.loads(args.profile.read_bytes()) if args.profile else None
    result = evaluate(thresholds, args.jar_sha256, reports, warm, profile)
    for name, criterion in result['detail'].items():
        print(f"{name}: {'PASS' if criterion['passed'] else 'FAIL'}")
    print(f"PERFORMANCE {'SIGNOFF' if result['passed'] else 'NOT SIGNED OFF'} scenarios={len(result['scenarios'])}")
    if args.out:
        with args.out.open('x', encoding='utf-8', newline='\n') as stream:
            json.dump(result, stream, indent=2, ensure_ascii=False, allow_nan=False)
            stream.write('\n')
    return 0 if result['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
