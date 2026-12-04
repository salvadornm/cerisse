#!/usr/bin/env python3
"""Run matching channel builds in isolated directories."""
import argparse
import json
from pathlib import Path
import shlex
import subprocess

HERE = Path(__file__).resolve().parent
SCHEMES = ("weno5", "teno5", "keep6")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=sorted(p.name for p in (HERE / "inputs").iterdir()))
    parser.add_argument("--scheme", choices=SCHEMES, action="append")
    parser.add_argument("--sgs", choices=["none", "wale"], default="none")
    parser.add_argument("--launch", default="", help="Command prefix, e.g. 'mpirun -np 8'")
    parser.add_argument("--bin-dir", type=Path, default=HERE)
    parser.add_argument("--output", type=Path, default=HERE / "runs")
    parser.add_argument("--exe-suffix", default="3d.gnu.ex",
                        help="AMReX build suffix, e.g. 3d.gnu.MPI.ex")
    parser.add_argument("--override", action="append", default=[], metavar="KEY=VALUE")
    args = parser.parse_args()
    if args.sgs == "wale" and not args.case.startswith("les") and args.case != "smoke":
        parser.error("Choose a LES or smoke input for WALE.")
    mach = "subsonic" if args.case == "dns_subsonic" else "supersonic"
    runs = []
    for scheme in args.scheme or SCHEMES:
        config = f"{scheme}-{args.sgs}-{mach}"
        exe = (args.bin_dir / f"channel-{config}{args.exe_suffix}").resolve()
        target = (args.output / args.case / config).resolve()
        if not exe.is_file():
            parser.error(f"Build {exe.name} first.")
        if target.exists() or any(target == run[0] for run in runs):
            parser.error(f"Run directory already selected or exists: {target}")
        runs.append((target, exe, scheme))
    failures = []
    for target, exe, scheme in runs:
        target.mkdir(parents=True)
        (target / "inputs").write_bytes((HERE / "inputs" / args.case).read_bytes())
        command = [*shlex.split(args.launch), str(exe), "inputs", *args.override]
        metadata = dict(case=args.case, scheme=scheme, sgs=args.sgs, mach=mach, command=command)
        print(f"Running {target}", flush=True)
        with (target / "solver.log").open("w") as log:
            result = subprocess.run(command, cwd=target, stdout=log, stderr=subprocess.STDOUT)
        metadata["returncode"] = result.returncode
        (target / "run.json").write_text(json.dumps(metadata, indent=2) + "\n")
        if result.returncode:
            failures.append(str(target / "solver.log"))
    if failures:
        parser.exit(1, "Failed runs:\n" + "\n".join(failures) + "\n")


if __name__ == "__main__":
    main()
