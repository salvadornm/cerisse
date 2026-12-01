#!/usr/bin/env python3
"""Compare two Cerisse snapshots with repeatable simulation workloads."""

import argparse
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import signal
import statistics
import subprocess
import sys
import tarfile
import tempfile


HERE = Path(__file__).resolve().parent
DEPENDENCIES = ("amrex", "PelePhysics", "sundials")
TIMER = re.compile(r"^Run Time advance\s*=\s*(\S+)", re.MULTILINE)
STEP = re.compile(r"^STEP = (\d+)\b", re.MULTILINE)


class CheckFailed(Exception):
    pass


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def snapshot(repo, ref, dest, deps, chemistry):
    dest.mkdir()
    if ref == "worktree":
        files = git(repo, "ls-files", "-z", "--cached", "--others", "--exclude-standard")
        for name in set(os.fsdecode(path) for path in files.split(b"\0") if path):
            source = repo / name
            if source.is_file() or source.is_symlink():
                target = dest / name
                target.parent.mkdir(parents=True, exist_ok=True)
                if source.is_symlink():
                    target.symlink_to(os.readlink(source))
                else:
                    shutil.copy2(source, target)
    else:
        with tempfile.TemporaryFile() as archive:
            subprocess.run(
                ["git", "-C", str(repo), "archive", ref], stdout=archive, check=True
            )
            archive.seek(0)
            with tarfile.open(fileobj=archive) as tar:
                tar.extractall(dest, filter="data")
    for name in DEPENDENCIES if chemistry else DEPENDENCIES[:1]:
        shutil.copytree(
            deps / name, dest / "lib" / name,
            ignore=shutil.ignore_patterns(
                ".git", "BUILD", "INSTALL", "tmp_build_dir", "*.ex", "CMakeCache.txt"
            ),
        )


def invoke(command, cwd, log, timeout, check=True):
    command = [str(arg) for arg in command]
    with log.open("w") as stream:
        stream.write(f"{json.dumps(command)}\n")
        stream.flush()
        try:
            with subprocess.Popen(
                command, cwd=cwd, env={**os.environ, "PWD": str(cwd), "LC_ALL": "C",
                                       "OMP_NUM_THREADS": "1"},
                stdout=stream, stderr=subprocess.STDOUT, start_new_session=True,
            ) as process:
                try:
                    code = process.wait(timeout=timeout)
                except (subprocess.TimeoutExpired, KeyboardInterrupt):
                    os.killpg(process.pid, signal.SIGKILL)
                    raise
        except subprocess.TimeoutExpired as exc:
            raise CheckFailed(f"Timed out after {timeout}s. See {log}") from exc
    if check and code:
        raise CheckFailed(f"Exit {code}. See {log}")
    return code


def executable(folder, pattern):
    matches = sorted(folder.glob(pattern))
    if len(matches) != 1:
        raise CheckFailed(f"Expected one executable matching {pattern} in {folder}, got {matches}")
    return matches[0]


def build(root, case, args, logs):
    folder = root / "tst/regtest" / case["directory"]
    command = [
        args.make, f"-j{args.jobs}", f"COMP={args.compiler}", "DEBUG=FALSE",
        "PRECISION=DOUBLE", "USE_MPI=FALSE", "USE_OMP=FALSE", "TINY_PROFILE=FALSE",
        f"USE_CUDA={'TRUE' if case.get('cuda') else 'FALSE'}",
        "USE_HIP=FALSE", "USE_SYCL=FALSE",
    ]
    if args.cxx:
        setting = "NVCC_CCBIN" if case.get("cuda") else "CXX"
        command.append(f"{setting}={args.cxx}")
    if case.get("cuda") and args.cuda_arch:
        command.append(f"CUDA_ARCH={args.cuda_arch}")
    if case.get("chemistry"):
        invoke([*command, "TPL"], folder, logs / "tpl.log", args.build_timeout)
    invoke(command, folder, logs / "build.log", args.build_timeout)
    pattern = "*.CUDA.ex" if case.get("cuda") else "*.ex"
    if not case.get("cuda"):
        matches = [path for path in folder.glob(pattern) if ".CUDA." not in path.name]
        if len(matches) == 1:
            return matches[0]
    return executable(folder, pattern)


def plot_metadata(plot):
    lines = (plot / "Header").read_text().splitlines()
    count = int(lines[1])
    offset = count + 2
    dimension = int(lines[offset])
    time = float(lines[offset + 1])
    levels = int(lines[offset + 2]) + 1
    # Header order after finest level: prob_lo, prob_hi, ratios, domains, steps.
    steps = [int(value) for value in lines[offset + 7].split()]
    if dimension < 1 or len(steps) != levels or not math.isfinite(time):
        raise CheckFailed(f"Invalid plotfile metadata in {plot}")
    return {"time": time, "steps": steps, "fields": sorted(lines[2:offset])}


def stage_inputs(case, source, folder):
    folder.mkdir()
    original = source / case["input"]
    # Fixed-step inputs must not also define CFL.
    contents = re.sub(r"(?m)^\s*cfl[ \t]*=.*$", "", original.read_text())
    (folder / "inputs").write_text(contents)
    for asset in case.get("assets", []):
        shutil.copy2(original.parent / asset, folder)


def simulate(binary, case, steps, folder, args, plots):
    folder.mkdir()
    for source in (folder.parent / "input").iterdir():
        shutil.copy2(source, folder)
    overrides = [
        *case["overrides"], "amr.max_level=0", f"max_step={steps}", "stop_time=1",
        "amr.checkpoint_files_output=0", "amr.plot_file=plt",
        f"amr.plot_files_output={int(plots)}", "amr.plot_per=-1", "amr.plot_int=-1", "amr.v=1",
    ]
    if not plots:
        overrides.extend(case.get("benchmark_overrides", []))
    log = folder / "solver.log"
    invoke([binary, "inputs", *overrides], folder, log, args.run_timeout)
    contents = log.read_text(errors="replace")
    observed = STEP.findall(contents)
    if not observed or int(observed[-1]) != steps:
        raise CheckFailed(f"Expected {steps} coarse steps. See {log}")
    timers = TIMER.findall(contents)
    if len(timers) != 1:
        raise CheckFailed(f"Expected one advance timer. See {log}")
    seconds = float(timers[0])
    if not math.isfinite(seconds) or seconds <= 0:
        raise CheckFailed(f"Invalid advance timer. See {log}")
    if not plots:
        return seconds
    plot = executable(folder, f"plt*{steps:05d}")
    metadata = plot_metadata(plot)
    expected_time = steps * float(next(
        entry.split("=", 1)[1] for entry in case["overrides"] if entry.startswith("time_step=")
    ))
    if metadata["steps"] != [steps] or not math.isclose(
        metadata["time"], expected_time, rel_tol=1e-10, abs_tol=1e-14
    ):
        raise CheckFailed(f"Expected step {steps} and time {expected_time}, got {metadata}")
    return plot, metadata


def numeric_rows(log, fields):
    rows = {}
    for line in log.read_text().splitlines():
        columns = line.split()
        if len(columns) == 3 and columns[0] in fields:
            try:
                rows[columns[0]] = [float(value) for value in columns[1:]]
            except ValueError:
                continue
    return rows


def compare(tools, plots, metadata, folder, args, case):
    fields = metadata["fields"]
    expected = {"pressure", "temperature", "x_velocity"}
    expected.update({"rho_OH"} if case.get("chemistry") else {"Density"})
    if missing := expected.difference(fields):
        raise CheckFailed(f"Missing expected fields: {', '.join(sorted(missing))}")
    result = {"plot": metadata, "absolute_tolerance": args.atol,
              "relative_tolerance": args.rtol}
    for side, plot in plots.items():
        log = folder / f"{side}-extrema.log"
        invoke([tools["fextrema"], plot], folder, log, args.run_timeout)
        extrema = numeric_rows(log, fields)
        if set(extrema) != set(fields) or any(
            not math.isfinite(value) for limits in extrema.values() for value in limits
        ):
            raise CheckFailed(f"Missing or non-finite field extrema. See {log}")
        for field in case.get("geometry_fields", []):
            minimum, maximum = extrema.get(field, (0, 0))
            if minimum != 0 or maximum != 1:
                raise CheckFailed(f"Expected both 0 and 1 in {field}. See {log}")
        if case.get("chemistry") and extrema.get("rho_OH", [0, 0])[1] <= 0:
            raise CheckFailed(f"Expected OH production in the reactive Sod case. See {log}")
    log = folder / "compare.log"
    code = invoke(
        [tools["fcompare"], "--abort_if_not_all_found", "--abs_tol", args.atol,
         "--rel_tol", args.rtol, plots["base"], plots["candidate"]],
        folder, log, args.run_timeout, check=False,
    )
    errors = numeric_rows(log, fields)
    result["field_errors"] = {
        field: {"absolute": absolute, "relative": relative}
        for field, (absolute, relative) in errors.items()
        if math.isfinite(absolute) and math.isfinite(relative)
    }
    result["status"] = "PASS" if code == 0 and set(result["field_errors"]) == set(fields) else "FAIL"
    if result["field_errors"]:
        result["largest_absolute_error_field"] = max(
            result["field_errors"], key=lambda field: result["field_errors"][field]["absolute"]
        )
    result["log"] = str(log)
    return result


def benchmark(binaries, case, folder, args):
    steps = case["benchmark_steps"]
    samples = {side: [] for side in binaries}
    for side, binary in binaries.items():
        simulate(binary, case, steps, folder / f"warmup-{side}", args, False)
    for index in range(args.repeats):
        order = ["base", "candidate"] if index % 2 == 0 else ["candidate", "base"]
        for side in order:
            value = simulate(binaries[side], case, steps, folder / f"sample-{index + 1}-{side}",
                             args, False)
            samples[side].append(value)
    medians = {side: statistics.median(values) for side, values in samples.items()}
    delta = medians["candidate"] - medians["base"]
    percent = 100 * delta / medians["base"]
    return {
        "status": "FAIL" if percent > args.max_slowdown else "PASS",
        "steps": steps, "samples_seconds": samples, "median_seconds": medians,
        "delta_seconds": delta, "delta_percent": percent,
        "max_slowdown_percent": args.max_slowdown,
    }


def run_case(name, case, roots, tools, output, args, gpu):
    folder = output / name
    folder.mkdir()
    result = {"case": name, "build": {}, "correctness": {"status": "NOT_RUN"},
              "performance": {"status": "NOT_RUN"}}
    if case.get("cuda") and not shutil.which("nvcc"):
        result.update(status="FAIL" if args.require_cuda else "SKIP", reason="nvcc is absent")
        return result

    binaries = {}
    for side, root in roots.items():
        stage = folder / side
        stage.mkdir()
        try:
            binaries[side] = build(root, case, args, stage)
            result["build"][side] = {"status": "PASS", "logs": str(stage)}
        except (CheckFailed, OSError) as exc:
            result["build"][side] = {"status": "FAIL", "reason": str(exc), "logs": str(stage)}
    if len(binaries) != 2:
        result["status"] = "FAIL"
        return result
    if case.get("cuda") and not gpu:
        status = "FAIL" if args.require_cuda else "SKIP"
        result.update(status=status, reason="CUDA compiled. No visible GPU detected")
        result["correctness"] = {"status": status, "reason": result["reason"]}
        return result

    try:
        stage_inputs(case, roots["candidate"], folder / "input")
        results = {
            side: simulate(binary, case, case["smoke_steps"], folder / f"smoke-{side}",
                           args, True)
            for side, binary in binaries.items()
        }
        if results["base"][1] != results["candidate"][1]:
            raise CheckFailed(f"Plotfile metadata differs. See {folder}")
        result["correctness"] = compare(
            tools, {side: run[0] for side, run in results.items()}, results["base"][1],
            folder, args, case,
        )
    except (CheckFailed, OSError, ValueError, IndexError) as exc:
        result["correctness"] = {"status": "FAIL", "reason": str(exc)}
    if args.benchmark and result["correctness"]["status"] == "PASS":
        try:
            result["performance"] = benchmark(binaries, case, folder, args)
        except (CheckFailed, OSError, ValueError) as exc:
            result["performance"] = {"status": "FAIL", "reason": str(exc)}
    result["status"] = (
        "FAIL" if any(result[key]["status"] == "FAIL" for key in ("correctness", "performance"))
        else "PASS"
    )
    return result


def visible_gpu(args):
    if args.assume_gpu:
        return True
    if os.environ.get("CUDA_VISIBLE_DEVICES") in ("", "-1"):
        return False
    smi = shutil.which("nvidia-smi")
    if not smi:
        return False
    try:
        result = subprocess.run([smi, "-L"], capture_output=True, timeout=10)
        return result.returncode == 0 and b"GPU " in result.stdout
    except (OSError, subprocess.TimeoutExpired):
        return False


def main():
    cases = json.loads((HERE / "cases.json").read_text())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=HERE.parents[2])
    parser.add_argument("--base", required=True, help="baseline Git revision")
    parser.add_argument("--candidate", default="worktree", help="Git revision or worktree")
    parser.add_argument("--case", action="append", choices=cases, help="repeat to select cases")
    parser.add_argument("--lib-dir", type=Path, help="dependency sources, defaults to REPO/lib")
    parser.add_argument("--output", type=Path, help="parent directory for a new report directory")
    parser.add_argument("--make", default="make")
    parser.add_argument("--compiler", default="gnu", help="AMReX COMP setting")
    parser.add_argument("--cxx", help="override CXX for GNU Make and CUDA host compiler")
    parser.add_argument("--jobs", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--build-timeout", type=int, default=1800)
    parser.add_argument("--run-timeout", type=int, default=300)
    parser.add_argument("--atol", type=float, default=1e-12)
    parser.add_argument("--rtol", type=float, default=1e-9)
    parser.add_argument("--benchmark", action="store_true")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--max-slowdown", type=float, default=10.0, metavar="PERCENT")
    parser.add_argument("--cuda-arch", help="CUDA architecture passed to AMReX, e.g. 8.6")
    parser.add_argument("--require-cuda", action="store_true", help="fail if CUDA cannot run")
    parser.add_argument("--assume-gpu", action="store_true", help="run CUDA without nvidia-smi detection")
    args = parser.parse_args()
    if min(args.jobs, args.build_timeout, args.run_timeout) < 1 or args.repeats < 3:
        parser.error("Use positive jobs/timeouts and at least three repeats")
    if any(not math.isfinite(value) or value < 0 for value in
           (args.atol, args.rtol, args.max_slowdown)):
        parser.error("Tolerances and maximum slowdown must be finite and nonnegative")
    args.repo = args.repo.resolve()
    deps = (args.lib_dir or args.repo / "lib").resolve()
    selected = list(dict.fromkeys(args.case or cases))
    if args.require_cuda and not any(cases[name].get("cuda") for name in selected):
        parser.error("--require-cuda needs a selected CUDA case")
    parent = (args.output or args.repo / "tst/regtest/run/results").resolve()
    parent.mkdir(parents=True, exist_ok=True)
    output = Path(tempfile.mkdtemp(prefix="regtest-", dir=parent))
    report = {
        "schema_version": 1, "host": platform.platform(),
        "settings": {key: str(value) if isinstance(value, Path) else value
                     for key, value in vars(args).items()},
        "cases": [],
    }
    try:
        head = git(args.repo, "rev-parse", "HEAD").decode().strip()
        refs = {
            side: ref if side == "candidate" and ref == "worktree" else git(
                args.repo, "rev-parse", "--verify", f"{ref}^{{commit}}"
            ).decode().strip()
            for side, ref in (("base", args.base), ("candidate", args.candidate))
        }
        report.update(revisions=refs, worktree_head=head if refs["candidate"] == "worktree" else None,
                      dependency_source=str(deps))
        roots = {}
        gpu = visible_gpu(args)
        active = [cases[name] for name in selected
                  if not cases[name].get("cuda") or shutil.which("nvcc")]
        chemistry = any(case.get("chemistry") for case in active)
        with tempfile.TemporaryDirectory(prefix="cerisse-regtest-") as work:
            for side, ref in refs.items():
                if active:
                    roots[side] = Path(work) / side
                    snapshot(args.repo, ref, roots[side], deps, chemistry)
            tools = {}
            if active and any(not case.get("cuda") or gpu for case in active):
                folder = roots["base"] / "lib/amrex/Tools/Plotfile"
                cmd = [args.make, f"-j{args.jobs}", f"COMP={args.compiler}",
                       "programs=fcompare fextrema"]
                if args.cxx:
                    cmd.append(f"CXX={args.cxx}")
                invoke(cmd, folder, output / "plot-tools.log", args.build_timeout)
                tools = {name: executable(folder, f"{name}.*.ex")
                         for name in ("fcompare", "fextrema")}
            for name in selected:
                print(f"Running {name}", flush=True)
                row = run_case(name, cases[name], roots, tools, output, args, gpu)
                report["cases"].append(row)
                perf = row["performance"]
                timing = ""
                if "delta_percent" in perf:
                    medians = perf["median_seconds"]
                    timing = (f"  {medians['base']:.6g}s -> {medians['candidate']:.6g}s"
                              f" ({perf['delta_seconds']:+.6g}s, {perf['delta_percent']:+.2f}%)")
                if row["correctness"].get("field_errors"):
                    field = row["correctness"]["largest_absolute_error_field"]
                    error = row["correctness"]["field_errors"][field]["absolute"]
                    timing += f"  max abs error={error:.6g} ({field})"
                print(f"{row['status']:4} {name}  correctness={row['correctness']['status']}"
                      f"  performance={perf['status']}{timing}"
                      f"  {row.get('reason', '')}", flush=True)
    except (CheckFailed, OSError, ValueError, subprocess.SubprocessError) as exc:
        report["error"] = str(exc)
        print(f"FAIL setup  {exc}", file=sys.stderr)
    report["status"] = (
        "FAIL" if "error" in report or any(row["status"] == "FAIL" for row in report["cases"])
        else "PASS" if any(row["status"] == "PASS" for row in report["cases"])
        else "SKIP"
    )
    path = output / "report.json"
    path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"{report['status']}  Report {path}")
    return int(report["status"] == "FAIL")


if __name__ == "__main__":
    sys.exit(main())
