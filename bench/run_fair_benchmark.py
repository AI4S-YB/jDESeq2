#!/usr/bin/env python3
"""Fail-closed Linux/WSL end-to-end R/Java benchmark (stdlib only, no builds).

Example (run INSIDE WSL; all arguments are Linux paths):
  python3 -I bench/run_fair_benchmark.py --jar /tmp/artifact/pure.jar \
    --strict-manifest /tmp/strict-corpus/manifest.json \
    --strict-summary /tmp/strict-corpus/strict.json --case constant_expr
Use --warmup 1 --measured 2 --validation-only for a runner smoke test.

Scope: every timed process runs ONE strict-corpus case in the profile its
directory holds (main 12-sample four-comparison, single pair with
sample_info.csv, or stage x genotype factorial LRT) and writes ALL CSVs of
that case, in a fresh process. Not shrink, PDF, or full-release performance.
Default 5 warmup + 20 measured PAIRS; alternating R/Java order, never concurrent.
Warmups warm OS caches, NOT a persistent R/JVM. No R result cache; no cache flush
or fsync/durable-storage claim. Both sides include startup, reads, computation,
serialization, writes and exit, timed externally by /usr/bin/time (0.01 s).

One CPU, serial numerical work, identical thread environment and RLIMIT_AS for
both sides. RLIMIT_AS is an address-space ceiling, NOT an RSS/cgroup limit;
JVM heap settings are recorded separately and are not claimed to equal R's
allocator. The host load and readable temperatures are recorded, not controlled.
This tool sets no performance SLA and never grants release signoff: thresholds
are confirmed in verify/config/performance-thresholds.json and evaluated by
bench/evaluate_performance.py over the reports this tool writes.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import re
import shutil
import signal
import statistics
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from urllib.parse import urlparse
from urllib.request import url2pathname
import zipfile

ROOT = Path(__file__).resolve().parents[1]
CASES = tuple(("all_zero_heavy apple107 apple128 apple145 apple85 apple_factorial "
               "big_effect borderline constant_expr extreme_libsize "
               "fuzz_01 fuzz_02 fuzz_03 fuzz_04 fuzz_05 fuzz_06 fuzz_07 fuzz_08 fuzz_09 fuzz_10 "
               "high_count high_disp litchi_real litchi_sub mid_scale poisson_pure rep7x7 "
               "single_count sparse_peaks tiny_rand").split())
COMPARISONS = ("J15_vs_J21", "T15_vs_T21", "J15_vs_T15", "J21_vs_T21")
SUFFIXES = ("results", "dispersions", "size_factors")
EXPECTED = tuple(f"{comp}_{suffix}.csv" for comp in COMPARISONS for suffix in SUFFIXES)
# Corpus cases whose Java tables are written with quoted fields.
QUOTED_CASES = ("apple85", "apple107", "apple128", "apple145")
# What one timed process of each corpus profile does; none includes shrinkage or PDFs.
SCOPES = {
    "main": "one main 12-sample case, four comparisons, 12 CSVs; not factorial/shrink/PDF/full release",
    "pair-quoted": "one single-pair corpus case with sample_info.csv and quoted tables, one DESeq fit, 3 CSVs; not shrink/PDF/full release",
    "pair-plain": "one single-pair corpus case with sample_info.csv and plain tables, one DESeq fit with outlier "
                  "replacement where replicates allow, 3 CSVs; not shrink/PDF/full release",
    "factorial": "one stage x genotype corpus case: two dispersion chains and three likelihood ratio tests, 3 CSVs; "
                 "not shrink/PDF/full release",
}
THREAD_ENV = {name: "1" for name in (
    "OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "RCPP_PARALLEL_NUM_THREADS")}
TIME_FORMAT = "elapsed_seconds=%e\npeak_rss_kib=%M\nexit_code=%x\nuser_seconds=%U\nsystem_seconds=%S"
LOAD = re.compile(r"\[class,load\s*\]\s+(\S+)\s+source:\s*(.+)")
PREFIXES = ("org.deseq2.", "dev.ludovic.netlib.", "org.netlib.", "com.github.fommil.netlib.")


class GateError(RuntimeError):
    pass


def require(condition, message):
    if not condition:
        raise GateError(message)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                         encoding="utf-8")
    temporary.replace(path)


def file_record(path):
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)}


def expected_for_case(case):
    if case == "apple_factorial":
        return [f"lrt_{part}.csv" for part in ("genotype", "stage", "interaction")]
    comps = ("KID_vs_BLO",) if case.startswith("apple") else ("T_vs_C",) if case == "rep7x7" else COMPARISONS
    return [f"{comp}_{suffix}.csv" for comp in comps for suffix in SUFFIXES]


def validate_binding(root, jar, manifest_path, summary_path):
    """Bind the legacy strict schema via its full file hashes + executed JAR logs.

    strict.json has no JAR field: merely accepting passed=true would NOT bind it.
    Require the exact 30/306 contract, manifest reference hashes, archived output
    hashes, zero exit status, and source-JAR class-load evidence for every case.
    These local records are provenance checks, not cryptographic attestations.
    """
    require(manifest_path.parent == summary_path.parent,
            "strict manifest and summary must belong to the same strict-corpus directory")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    jar_hash = sha256(jar)
    require(manifest.get("jar_sha256") == jar_hash, "JAR SHA does not match strict manifest")
    profiles = {c: "quoted" if c in ("apple85", "apple107", "apple128", "apple145") else "main" for c in CASES}
    require(manifest.get("profiles") == profiles, "strict corpus must contain the fixed 30 profiles")
    require(summary.get("passed") is True and summary.get("level") == "bytes" and
            summary.get("structural_errors") == [] and summary.get("numeric_differences") == 0 and
            summary.get("byte_different_files") == 0 and summary.get("files_checked") == 306,
            "a passed 306-file byte-level strict summary is required")
    keys = {f"{case}/{name}" for case in CASES for name in expected_for_case(case)}
    require(set(summary.get("files", {})) == keys, "strict summary file set differs from the 306-file contract")
    inputs = manifest.get("inputs", {})
    allowed = set()
    for case in CASES:
        prefix = f"verify/corpus/{case}/"
        allowed.add(prefix + "counts.csv")
        allowed.update(prefix + "ref/" + name for name in expected_for_case(case))
        for name in ("sample_info.csv", "annotation.csv"):
            if (root / prefix / name).is_file():
                allowed.add(prefix + name)
    require(set(inputs) == allowed, "manifest input/reference set changed or is incomplete")
    for relative, digest in inputs.items():
        require(sha256(root / relative) == digest, "strict input/reference hash changed: " + relative)
    archive = summary_path.parent
    for key, entry in summary["files"].items():
        case, name = key.split("/")
        digest = inputs[f"verify/corpus/{case}/ref/{name}"]
        require(entry.get("bytes_equal") is True and entry.get("reference_sha256") == digest and
                entry.get("java_sha256") == digest, "strict file hash binding failed: " + key)
        require(entry.get("columns") and all(s.get("different") == 0 and s.get("n") == s.get("same")
                                            for s in entry["columns"].values()),
                "strict numeric file evidence failed: " + key)
        actual = archive / case / name
        require(sha256(actual) == digest, "archived strict output changed: " + key)
    status = (archive / "status.tsv").read_text(encoding="utf-8").splitlines()
    require(len(status) == 30 and set(status) == {c + "\t0" for c in CASES},
            "strict subprocess status must show all 30 real zero exits")
    with zipfile.ZipFile(jar) as package:
        jar_manifest = package.read("META-INF/MANIFEST.MF").decode("utf-8")
    require(not re.search(r"^Class-Path:", jar_manifest, re.M | re.I),
            "external manifest Class-Path is not allowed")
    logs, source_hashes, loaded_total = {}, {}, 0
    for case in CASES:
        log = archive / (case + ".run.log")
        loaded = LOAD.findall(log.read_text(encoding="utf-8", errors="replace"))
        require(any(c == "org.deseq2.DESeqAnalysis" for c, _ in loaded),
                "missing executed CLI class-load evidence: " + case)
        loaded_total += len(loaded)
        bound_classes = set()
        for name, source in loaded:
            if not name.startswith(PREFIXES):
                continue
            require(not (name.startswith(PREFIXES[1:]) and
                         any(token in name.rsplit(".", 1)[-1] for token in ("InstanceBuilder", "JNI", "Native"))),
                    "forbidden backend class in strict evidence: " + name)
            # HotSpot logs generated lambdas with the already-loaded host class
            # as source, rather than a file URI. Bind that host first, never
            # accept arbitrary non-file sources or merely a matching prefix.
            if name.startswith(source + "$$Lambda$") and source in bound_classes:
                continue
            uri = urlparse(source.strip())
            require(uri.scheme == "file" and not uri.netloc, "unbound backend/production class source: " + source)
            source_path = Path(url2pathname(uri.path)).resolve()
            if source_path not in source_hashes:
                source_hashes[source_path] = sha256(source_path)
            require(source_hashes[source_path] == jar_hash, "class loaded from a different artifact: " + source)
            bound_classes.add(name)
        logs[case] = file_record(log)
    return {"jar_sha256": jar_hash, "manifest": file_record(manifest_path),
            "summary": file_record(summary_path), "status": file_record(archive / "status.tsv"),
            "strict_java_version": file_record(archive / "java-version.log"),
            "cases": 30, "csv_files": 306, "inputs_verified": len(inputs),
            "backend_audit": {"scope": "previous executed 30-case CLI classpath; not every dependency API",
                              "loaded_records": loaded_total, "forbidden_classes": [], "logs": logs},
            "manifest_data": manifest}


def profile_for(case, directory):
    """The corpus profile of a strict case, from the metadata its directory holds."""
    if (directory / "annotation.csv").is_file():
        return "factorial"
    if (directory / "sample_info.csv").is_file():
        return "pair-quoted" if case in QUOTED_CASES else "pair-plain"
    return "main"


def host_load():
    """Load average and readable sensor temperatures of the shared host.

    Both are environment limits of a measurement, not controls: None or an
    empty mapping means the host does not expose them (typical under WSL).
    """
    def read(path):
        try:
            return Path(path).read_text(encoding="utf-8").strip()
        except OSError:
            return None
    temperatures = {}
    for folder, pattern in (("/sys/class/thermal", "thermal_zone*/temp"), ("/sys/class/hwmon", "hwmon*/temp*_input")):
        for path in sorted(Path(folder).glob(pattern)) if Path(folder).is_dir() else []:
            value = read(path)
            if value and value.lstrip("-").isdigit():
                temperatures[str(path.relative_to("/"))] = int(value) / 1000
    return {"loadavg": read("/proc/loadavg"), "temperatures_c": temperatures}


def validate_case(root, case):
    """The workload of one strict-corpus case: layout, expected files and how each side is invoked."""
    require(case in CASES, "unknown strict-corpus case: " + case)
    directory = root / "verify/corpus" / case
    profile = profile_for(case, directory)
    expected = list(expected_for_case(case))
    with (directory / "counts.csv").open(newline="", encoding="utf-8") as stream:
        reader = csv.reader(stream)
        header = next(reader)
        rows = sum(1 for _ in reader)
    require(len(header) >= 2 and len(set(header[1:])) == len(header) - 1, "sample names must be present and unique")
    samples = header[1:]
    workload = {"case": case, "profile": profile, "genes": rows, "samples": samples,
                "csv_files_per_process": expected, "metadata": [], "java_options": ["-Ddeseq2.csv.profile=main"],
                "r_profile": None}
    if profile == "main":
        require(len(header) == 13 and [x[:3] for x in samples] == [g for g in ("J15", "J21", "T15", "T21") for _ in range(3)],
                "counts must have the exact ordered 12-sample main layout")
        workload["comparisons"] = list(COMPARISONS)
    else:
        # Both sides take the sample order of the metadata file, so it must be the column order.
        metadata_name = "annotation.csv" if profile == "factorial" else "sample_info.csv"
        with (directory / metadata_name).open(newline="", encoding="utf-8") as stream:
            records = [row for row in csv.reader(stream) if row]
        require(len(records) >= 3 and records[0][:2] == (["sample", "stage"] if profile == "factorial" else ["sample", "group"]),
                "metadata must start with the sample column: " + metadata_name)
        require([row[0].strip() for row in records[1:]] == samples,
                "metadata must list the samples in count-column order")
        if profile != "factorial":
            require(len({row[1].strip() for row in records[1:]}) == 2, "a pair profile needs exactly two groups")
        if case in QUOTED_CASES:
            workload["java_options"] = ["-Ddeseq2.csv.profile=quoted"]
        if profile == "factorial":
            workload["java_options"].append("-Ddeseq2.factorial.reference=true")
            workload["comparisons"] = [name[4:-4] for name in expected]
        else:
            workload["comparisons"] = [name[:-len("_results.csv")] for name in expected]
        # Both files are staged; the R recipe reads the annotation, Java the sample_info.
        workload["metadata"] = ["sample_info.csv", "annotation.csv"] if profile == "factorial" else ["sample_info.csv"]
        workload["java_arguments"] = ["sample_info.csv"]
        workload["r_arguments"] = ["annotation.csv"] if profile == "factorial" else ["sample_info.csv"]
        workload["r_profile"] = "--" + profile
    require(rows > 0, "empty counts")
    return workload


def create_output(parent):
    parent = parent.resolve(strict=True)
    tmp = Path("/tmp").resolve()
    # Require an actual resolved C: user temp subtree, never a workspace
    # path or a hard-coded developer account in the source distribution.
    windows_tmp = re.match(r"^/mnt/c/Users/[^/]+/AppData/Local/Temp(?:/|$)", parent.as_posix())
    require(parent == tmp or tmp in parent.parents or windows_tmp is not None,
            "output parent must be WSL/Linux /tmp or the user's C: temporary directory (never J:)")
    return Path(tempfile.mkdtemp(prefix="fair-bench.", dir=parent))


def linux_tool(value):
    found = shutil.which(value)
    require(found is not None, "missing tool: " + value)
    path = Path(found).resolve()
    with path.open("rb") as stream:
        require(stream.read(4) == b"\x7fELF", "tool must be a Linux ELF executable, not a Windows/host launcher: " + str(path))
    return str(path)


def controlled_env(output):
    # Do not inherit JVM injectors, CLASSPATH, LD_PRELOAD, R startup files, or host PATH.
    for name in ("home", "tmp"):
        (output / name).mkdir()
    return {"PATH": "/usr/bin:/bin", "HOME": str(output / "home"), "TMPDIR": str(output / "tmp"),
            "LANG": "C", "LC_ALL": "C", "TZ": "UTC", "OMP_DYNAMIC": "FALSE", "MKL_DYNAMIC": "FALSE",
            **THREAD_ENV}


def wrapped_command(command, cpu, memory_bytes, tools):
    return [tools["taskset"], "--cpu-list", str(cpu), tools["prlimit"],
            f"--as={memory_bytes}:{memory_bytes}", "--core=0:0", "--", *map(str, command)]


def parse_time(path):
    text = path.read_text(encoding="utf-8", errors="replace")
    fields = dict(re.findall(r"^(elapsed_seconds|peak_rss_kib|exit_code|user_seconds|system_seconds)=([^\n]+)$", text, re.M))
    require(len(fields) == 5, "missing GNU time metrics")
    result = {k: int(v) if k in ("peak_rss_kib", "exit_code") else float(v) for k, v in fields.items()}
    require(all(math.isfinite(v) and v >= 0 for v in result.values()), "invalid GNU time metrics")
    match = re.search(r"^Command terminated by signal (\d+)$", text, re.M)
    result["signal"] = int(match.group(1)) if match else None
    return result


def run_process(command, directory, run_id, env, cpu, memory_bytes, tools, timeout):
    """Never use a shell or lose stderr/exit status. A new directory per process."""
    directory.mkdir()
    (directory / "tmp").mkdir()
    process_env = dict(env, TMPDIR=str(directory / "tmp"))
    stdout_path, stderr_path = directory / "stdout.log", directory / "stderr.log"
    time_path = directory / "time.txt"
    actual = [tools["time"], "-o", str(time_path), "-f", TIME_FORMAT,
              *wrapped_command(command, cpu, memory_bytes, tools)]
    record = {"run_id": run_id, "command": list(map(str, command)), "timed_command": actual,
              "cwd": str(directory), "env": process_env, "admitted": False,
              "started_utc": datetime.now(timezone.utc).isoformat(), "timeout_seconds": timeout,
              "returncode": None, "time_returncode": None, "timed_out": False}
    write_json(directory / "run.json", record)
    start = time.perf_counter()
    try:
        with stdout_path.open("wb") as stdout, stderr_path.open("wb") as stderr:
            proc = subprocess.Popen(actual, cwd=directory, env=process_env, stdout=stdout,
                                    stderr=stderr, start_new_session=True)
            try:
                record["time_returncode"] = proc.wait(timeout=timeout)
            except (subprocess.TimeoutExpired, KeyboardInterrupt) as error:
                os.killpg(proc.pid, signal.SIGKILL)
                record["time_returncode"] = proc.wait()
                record["timed_out"] = isinstance(error, subprocess.TimeoutExpired)
                record["error"] = type(error).__name__ + ": process group killed; application exit unavailable"
        if time_path.exists():
            try:
                metrics = parse_time(time_path)
                record["metrics"] = metrics
                record["returncode"] = -metrics["signal"] if metrics["signal"] else metrics["exit_code"]
                expected_exit = 128 + metrics["signal"] if metrics["signal"] else metrics["exit_code"]
                require(record["time_returncode"] == expected_exit, "GNU time/application exit status disagree")
            except (GateError, ValueError) as error:
                record["error"] = str(error)
        else:
            record["error"] = "GNU time report missing"
    except OSError as error:
        record["error"] = str(error)
    record["external_wall_seconds"] = time.perf_counter() - start
    record["finished_utc"] = datetime.now(timezone.utc).isoformat()
    record["logs"] = {p.name: file_record(p) for p in (stdout_path, stderr_path, time_path) if p.exists()}
    record["process_ok"] = (record["returncode"] == 0 and record["time_returncode"] == 0 and
                            not record["timed_out"] and "error" not in record)
    write_json(directory / "run.json", record)
    return record


def check_pair(r_dir, java_dir, reference_dir, expected=EXPECTED):
    """Literal bytes, not a numeric/tolerance/CSV-normalizing comparison."""
    expected = list(expected)
    directories = {"R": r_dir, "Java": java_dir, "strict_reference": reference_dir}
    hashes, errors = {}, []
    for label, directory in directories.items():
        files = {p.name for p in directory.iterdir()} if directory.is_dir() else set()
        if files != set(expected):
            errors.append(f"{label} output set mismatch: missing={sorted(set(expected) - files)} extra={sorted(files - set(expected))}")
        hashes[label] = {}
        for name in sorted(files):
            path = directory / name
            if path.is_symlink() or not path.is_file():
                errors.append(label + " is not a regular non-symlink file: " + name)
            else:
                hashes[label][name] = file_record(path)
    for name in expected:
        if not all(name in hashes[label] for label in directories):
            continue
        r_bytes = (r_dir / name).read_bytes()
        if r_bytes != (java_dir / name).read_bytes():
            errors.append("R/Java raw byte mismatch: " + name)
        if r_bytes != (reference_dir / name).read_bytes():
            errors.append("R/strict-reference raw byte mismatch: " + name)
    return {"passed": not errors, "errors": errors, "files": hashes}


def verify_inventory(inventory):
    for path, digest in inventory.items():
        require(sha256(Path(path)) == digest, "staged artifact/input/tool/reference changed: " + path)


def execute_pair(phase, index, output, commands, reference, inventory, settings, expected=EXPECTED):
    pair_id = f"{phase}-{index:03d}"
    directory = output / pair_id
    directory.mkdir()
    pair = {"pair_id": pair_id, "phase": phase, "order": ["R", "Java"] if index % 2 else ["Java", "R"],
            "runs": {}, "admitted": False}
    try:
        verify_inventory(inventory)
        for side in pair["order"]:
            run_id = output.name + "/" + pair_id + "/" + side
            trial_dir = directory / side
            # "@output" marks the output argument where the entry point takes it.
            command = ([str(trial_dir / "output") if a == "@output" else a for a in commands[side]]
                       if "@output" in commands[side] else [*commands[side], str(trial_dir / "output")])
            record = run_process(command, trial_dir, run_id, **settings)
            pair["runs"][side] = record
            # Preserve hashes of partial outputs even when the child exits nonzero.
            result_dir = trial_dir / "output"
            record["output_files"] = {p.name: file_record(p) for p in result_dir.iterdir()
                                      if p.is_file() and not p.is_symlink()} if result_dir.is_dir() else {}
            write_json(trial_dir / "run.json", record)
            require(record["process_ok"], f"subprocess failed: {run_id}; returncode={record['returncode']}; see {trial_dir}")
        pair["byte_check"] = check_pair(directory / "R/output", directory / "Java/output", reference, expected)
        require(pair["byte_check"]["passed"], "; ".join(pair["byte_check"]["errors"]))
        verify_inventory(inventory)
        pair["admitted"] = phase == "measured"
        for side, record in pair["runs"].items():
            record["bytes_verified"] = True
            record["admitted"] = pair["admitted"]
            write_json(directory / side / "run.json", record)
    except (GateError, OSError) as error:
        pair["error"] = str(error)
    write_json(directory / "pair.json", pair)
    return pair


def percentile(values, probability):
    values = sorted(values)
    rank = (len(values) - 1) * probability
    lo = math.floor(rank)
    hi = math.ceil(rank)
    return values[lo] + (values[hi] - values[lo]) * (rank - lo)


def summarize(pairs, seed=20261212, bootstrap=5000):
    require(pairs and all(p["admitted"] and p["phase"] == "measured" and
                         p["byte_check"]["passed"] and all(r["process_ok"] for r in p["runs"].values())
                         for p in pairs), "unverified/failed/warmup pairs cannot enter performance statistics")
    n = len(pairs)
    rng = random.Random(seed)
    draws = [[rng.randrange(n) for _ in range(n)] for _ in range(bootstrap)]
    result = {"pairs": n, "p95_method": "linear interpolation / R type 7",
              "ci": {"level": 0.95, "method": "paired percentile bootstrap of process pairs", "resamples": bootstrap,
                     "seed": seed, "caveat": "descriptive; small n and dependent/co-hosted samples limit inference, especially p95"},
              "outliers": "1-based measured pair positions outside Tukey's fences (Q1-1.5 IQR, Q3+1.5 IQR); reported, never excluded"}
    for metric in ("elapsed_seconds", "peak_rss_kib"):
        result[metric] = {}
        values = {side: [p["runs"][side]["metrics"][metric] for p in pairs] for side in ("R", "Java")}
        resampled = {}
        for side, observations in values.items():
            resampled[side] = {"median": [], "p95": []}
            for draw in draws:
                sample = [observations[i] for i in draw]
                resampled[side]["median"].append(statistics.median(sample))
                resampled[side]["p95"].append(percentile(sample, 0.95))
            q1, q3 = percentile(observations, 0.25), percentile(observations, 0.75)
            result[metric][side] = {"median": statistics.median(observations), "p95": percentile(observations, 0.95),
                "tukey_outlier_pairs": [i + 1 for i, v in enumerate(observations)
                                        if v < q1 - 1.5 * (q3 - q1) or v > q3 + 1.5 * (q3 - q1)],
                **{stat + "_ci95": [percentile(samples, 0.025), percentile(samples, 0.975)]
                   for stat, samples in resampled[side].items()}}
        ratio = {}
        for stat in ("median", "p95"):
            denominator = result[metric]["R"][stat]
            draws_r = resampled["R"][stat]
            if denominator <= 0 or any(x <= 0 for x in draws_r):
                ratio[stat] = None
                ratio[stat + "_ci95"] = None
            else:
                ratio[stat] = result[metric]["Java"][stat] / denominator
                samples = [j / r for j, r in zip(resampled["Java"][stat], draws_r)]
                ratio[stat + "_ci95"] = [percentile(samples, 0.025), percentile(samples, 0.975)]
        result[metric]["Java_over_R"] = ratio
    return result


def parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--case", default="constant_expr")
    ap.add_argument("--jar", required=True, type=Path)
    ap.add_argument("--strict-manifest", required=True, type=Path)
    ap.add_argument("--strict-summary", required=True, type=Path)
    ap.add_argument("--output-parent", type=Path, default=Path("/tmp"))
    ap.add_argument("--warmup", type=int, default=5)
    ap.add_argument("--measured", type=int, default=20)
    ap.add_argument("--validation-only", action="store_true", help="required for fewer than 5 warmup/20 measured pairs; no performance signoff")
    ap.add_argument("--cpu", type=int, help="one allowed logical CPU; default is the first allowed CPU")
    ap.add_argument("--memory-mib", type=int, default=8192, help="identical enforced RLIMIT_AS, NOT an RSS cap")
    ap.add_argument("--java-heap-mib", type=int, default=4096)
    ap.add_argument("--java", default="java")
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--timeout", type=float, default=1800, help="seconds per complete process; timeout fails the benchmark")
    return ap


def main(argv=None):
    args = parser().parse_args(argv)
    output, report = None, None
    try:
        require(sys.platform.startswith("linux"), "run the entire runner inside ONE Linux/WSL environment")
        require(args.warmup >= 0 and args.measured >= 1 and math.isfinite(args.timeout) and args.timeout > 0,
                "invalid run count or timeout")
        require(args.validation_only or (args.warmup >= 5 and args.measured >= 20),
                "short runs require --validation-only; they are not performance signoff")
        require(args.java_heap_mib >= 256 and args.memory_mib >= args.java_heap_mib + 2048,
                "address-space limit must exceed JVM heap by at least 2048 MiB")
        root, jar, manifest_path, summary_path = (p.resolve(strict=True) for p in
                                                 (args.root, args.jar, args.strict_manifest, args.strict_summary))
        output = create_output(args.output_parent)
        print("FAIR_BENCH_RUN " + str(output), flush=True)
        report = {"run_id": output.name, "output": str(output), "started_utc": datetime.now(timezone.utc).isoformat(),
                  "status": "preflight", "classification": "runner_validation_only" if args.validation_only else "scoped_benchmark_no_sla",
                  "performance_signoff": False, "sla_thresholds": None, "statistics": None,
                  "scope": "one main 12-sample case, four comparisons, 12 CSVs; not factorial/shrink/PDF/full release",
                  "requested": {"warmup_pairs": args.warmup, "measured_pairs": args.measured}, "pairs": []}
        write_json(output / "summary.json", report)
        binding = validate_binding(root, jar, manifest_path, summary_path)
        report["strict_binding"] = {k: v for k, v in binding.items() if k != "manifest_data"}
        workload = validate_case(root, args.case)
        expected = workload["csv_files_per_process"]
        case_dir = root / "verify/corpus" / args.case
        report["workload"] = workload
        report["scope"] = SCOPES[workload["profile"]]
        stage = output / "staged"
        stage.mkdir()
        reference = stage / "reference"
        reference.mkdir()
        copies = [(jar, stage / "deseq2-pure-java.jar"),
                  (case_dir / "counts.csv", stage / "counts.csv"),
                  (Path(__file__).with_name("run_fair_reference.R"), stage / "run_fair_reference.R"),
                  (Path(__file__).resolve(), stage / "run_fair_benchmark.py"),
                  (manifest_path, stage / "strict-manifest.json"), (summary_path, stage / "strict-summary.json")]
        copies += [(case_dir / name, stage / name) for name in workload["metadata"]]
        copies += [(case_dir / "ref" / name, reference / name) for name in expected]
        inventory = {}
        for source, destination in copies:
            shutil.copyfile(source, destination)
            require(sha256(source) == sha256(destination), "staging hash mismatch: " + str(source))
            inventory[str(destination)] = sha256(destination)
        require(inventory[str(stage / "deseq2-pure-java.jar")] == binding["jar_sha256"], "staged JAR lost strict binding")
        require(inventory[str(stage / "strict-manifest.json")] == binding["manifest"]["sha256"] and
                inventory[str(stage / "strict-summary.json")] == binding["summary"]["sha256"],
                "strict evidence changed during staging")
        staged_inputs = [(name, stage / name) for name in ["counts.csv", *workload["metadata"]]]
        staged_inputs += [("ref/" + n, reference / n) for n in expected]
        for name, path in staged_inputs:
            require(inventory[str(path)] == binding["manifest_data"]["inputs"][f"verify/corpus/{args.case}/{name}"],
                    "staged case lost strict binding: " + name)
        tools = {name: linux_tool(value) for name, value in
                 (("java", args.java), ("Rscript", args.rscript), ("time", "/usr/bin/time"),
                  ("taskset", "taskset"), ("prlimit", "prlimit"), ("python", sys.executable))}
        allowed_cpus = sorted(os.sched_getaffinity(0))
        cpu = allowed_cpus[0] if args.cpu is None else args.cpu
        require(cpu in allowed_cpus, "requested CPU is not in the allowed affinity set")
        env = controlled_env(output)
        memory_bytes = args.memory_mib * 1024 * 1024
        settings = dict(env=env, cpu=cpu, memory_bytes=memory_bytes, tools=tools, timeout=args.timeout)
        java_options = ["-Xms256m", f"-Xmx{args.java_heap_mib}m", "-XX:ActiveProcessorCount=1", "-XX:+UseSerialGC",
                        "-Djava.util.concurrent.ForkJoinPool.common.parallelism=1", *workload["java_options"]]
        report["environment"] = {"uname": list(platform.uname()), "python": sys.version,
            "cpuinfo": Path("/proc/cpuinfo").read_text(), "meminfo": Path("/proc/meminfo").read_text(),
            "parent_affinity": allowed_cpus, "affinity": [cpu], "numerical_threads": 1, "env": env,
            "rlimit_as_bytes": memory_bytes, "memory_semantics": "same virtual-address-space ceiling; not an RSS cap",
            "jvm_options": java_options, "tools": {k: file_record(Path(v)) for k, v in tools.items()},
            # The shared host's load and temperature are recorded, not controlled.
            "host_load": {"start": host_load()}}
        report["staged_sha256"] = inventory
        report["timing"] = {"primary": "GNU /usr/bin/time %e (seconds, 0.01 s resolution)", "rss": "%M (KiB)",
            "boundary": "external full process startup through exit, including read/fit/serialize/write and identical exec wrappers",
            "supplemental": "Python external monotonic wall time (also includes time launcher/wait overhead)",
            "cache_policy": "fresh processes, fresh output dirs; no R result cache; OS caches not flushed; no fsync claim",
            "order": "sequential alternating R/Java and Java/R pairs; no concurrent sides"}
        report["probes"] = {}
        probe_code = ("import json,os,resource; print(json.dumps({'affinity':sorted(os.sched_getaffinity(0)),"
                      "'rlimit_as':resource.getrlimit(resource.RLIMIT_AS),'env':dict(os.environ)}))")
        probes = {"controls": [tools["python"], "-I", "-c", probe_code],
                  "java-version": [tools["java"], *java_options, "-version"],
                  "r-metadata": [tools["Rscript"], "--vanilla", str(stage / "run_fair_reference.R"), "--metadata"],
                  "time-version": [tools["time"], "--version"]}
        for name, command in probes.items():
            record = run_process(command, output / name, output.name + "/" + name, **settings)
            report["probes"][name] = record
            require(record["process_ok"], f"preflight probe failed: {name}; see {output / name}")
        controls = json.loads((output / "controls/stdout.log").read_text())
        require(controls["affinity"] == [cpu] and controls["rlimit_as"] == [memory_bytes, memory_bytes] and
                all(controls["env"].get(k) == v for k, v in THREAD_ENV.items()), "CPU/memory/thread controls not effective")
        r_metadata = (output / "r-metadata/stdout.log").read_text()
        require("R_SOURCE_VERSION=4.1.2\n" in r_metadata and "DESEQ2_SOURCE_VERSION=1.34.0\n" in r_metadata,
                "R/DESeq2 version contract failed")
        report["source_versions"] = {"R": "4.1.2", "DESeq2": "1.34.0",
            "R_session_metadata": str(output / "r-metadata/stdout.log"),
            "JVM_version": (output / "java-version/stderr.log").read_text()}
        script = str(stage / "run_fair_reference.R")
        commands = {"R": [tools["Rscript"], "--vanilla", script, *([workload["r_profile"]] if workload["r_profile"] else []),
                          str(stage / "counts.csv"), *[str(stage / n) for n in workload.get("r_arguments", [])], "@output"],
                    "Java": [tools["java"], *java_options, "-cp", str(stage / "deseq2-pure-java.jar"),
                             "org.deseq2.DESeqAnalysis", str(stage / "counts.csv"), "@output",
                             *[str(stage / n) for n in workload.get("java_arguments", [])]]}
        report["status"] = "running"
        write_json(output / "summary.json", report)
        for phase, count in (("warmup", args.warmup), ("measured", args.measured)):
            for index in range(1, count + 1):
                pair = execute_pair(phase, index, output, commands, reference, inventory, settings, expected)
                report["pairs"].append(pair)
                write_json(output / "summary.json", report)
                require("error" not in pair, f"{pair['pair_id']}: {pair.get('error')}")
                print("PAIR PASS " + pair["pair_id"] + f" bytes={len(expected)}/{len(expected)} " + " ".join(
                    f"{side}={pair['runs'][side]['metrics']['elapsed_seconds']:.2f}s/{pair['runs'][side]['metrics']['peak_rss_kib']}KiB"
                    for side in ("R", "Java")), flush=True)
        verify_inventory(inventory)
        measured = [p for p in report["pairs"] if p["phase"] == "measured"]
        report["statistics"] = summarize(measured)
        report["environment"]["host_load"]["end"] = host_load()
        report["status"] = "passed"
        report["finished_utc"] = datetime.now(timezone.utc).isoformat()
        write_json(output / "summary.json", report)
        print("FAIR BENCH PASS " + report["classification"] + " (NO SLA / NO RELEASE SIGNOFF)")
        print(json.dumps(report["statistics"], indent=2))
        print("REPORT " + str(output / "summary.json"))
        return 0
    except (GateError, OSError, ValueError, KeyError, TypeError, zipfile.BadZipFile, KeyboardInterrupt) as error:
        if report is not None:
            report.update(status="failed", error=str(error), statistics=None,
                          finished_utc=datetime.now(timezone.utc).isoformat())
            write_json(output / "summary.json", report)
        print(f"FAIR BENCH FAIL: {error}" + (f"; artifacts: {output}" if output else ""), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
