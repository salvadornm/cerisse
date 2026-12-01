# Cerisse regression runner

Compare two Git snapshots by building and running the same simulation workload on each. The runner reports build status, numerical correctness, and optional timing changes. Use it from a local checkout, a CI runner, or an AWS instance with the same dependencies.

## Prerequisites

- Python 3.12+, Git, GNU Make, and a compiler with C++20 support. On macOS, supply a suitable GNU compiler with `--cxx g++-15` (adjust for the installed version). Use `--make gmake` if GNU Make is installed under that name.
- AMReX sources in `lib/amrex`. The chemistry case also needs PelePhysics in `lib/PelePhysics`, SUNDIALS in `lib/sundials`, and CMake to build the SUNDIALS libraries. Use the versions configured by `lib/install.sh` or point `--lib-dir` to a directory with the corresponding sources.
- For CUDA, put `nvcc` on PATH and use a CUDA toolkit and host compiler that together support C++20. Running the case also requires a visible NVIDIA GPU and a compatible driver. Select the GPU and architecture, for example `CUDA_VISIBLE_DEVICES=0` and `--cuda-arch 8.6`.

The runner copies dependency sources and builds in temporary directories. Both revisions use the same dependency tree. Allow room for the two sets of build artifacts and the retained reports. Select one case during development to avoid rebuilding the full matrix.

## Run locally

From the repository root:

```sh
# Compare against the last commit, including staged, unstaged, and nonignored untracked changes
python3 tst/regtest/run/run.py --base HEAD

# Compare two commits and include timings
python3 tst/regtest/run/run.py --base HEAD^ --candidate HEAD --benchmark

# Reproduce one failure
python3 tst/regtest/run/run.py --base HEAD --case polygon_bvh --jobs 4

# Require a CUDA build and simulation
CUDA_VISIBLE_DEVICES=0 python3 tst/regtest/run/run.py --base HEAD \
  --case riemann_cuda --require-cuda --cuda-arch 8.6 --benchmark
```

By default, the runner selects all cases. Repeat `--case` to select several. Add `--output /path/to/reports` to change the artifact location. Use `--help` for build and simulation timeouts, tolerances, and other settings.

When `nvcc` is absent, CUDA is skipped. When the compiler is available, both revisions are built. A compiler failure fails the case and keeps the build logs. With a successful build but no detected GPU, the summary reports a skip and the JSON retains both build passes. Use `--require-cuda` to make either skip a failure on a GPU runner. GPU detection uses `nvidia-smi`; use `--assume-gpu` when a device is accessible but that utility is unavailable.

## Cases and comparisons

| Case | Coverage |
| --- | --- |
| `riemann` | 1D shock tube and basic hydrodynamics |
| `cylinder` | 2D embedded boundary and volume fraction |
| `polygon_bvh` | 2D immersed boundary and solid mask using the CPU BVH |
| `sod_chem` | BurkeDryer reacting shock tube, PelePhysics and CVODE |
| `riemann_cuda` | Shock tube compiled and executed with the AMReX CUDA backend |

Each case uses double precision, a single process, a fixed timestep, and one grid level. The runner stages the candidate's existing input and geometry assets once and gives both revisions that workload. Input or geometry changes therefore affect the shared workload. Review those changes independently if the inputs themselves are under test. Case definitions and workload overrides are in `cases.json`.

A smoke comparison requires both solvers to reach the configured final step and time, produce the expected fields, and yield finite field values. The EB and IBM cases also verify that the geometry field contains both fluid and solid values. In the reactive case, the runner checks that OH is present after advancement. Both initial states have zero OH.

AMReX `fcompare` compares the entire final plotfile, including solid cells and the geometry fields. For each field it computes the largest absolute difference and divides it by the baseline field's largest absolute value to obtain a relative error. A field passes if either error is within tolerance. The defaults are `--atol 1e-12 --rtol 1e-9`. A changed grid or field set fails the comparison. The same-revision check is a useful sanity check for the chosen compiler and hardware.

## Performance

`--benchmark` runs only after a case passes correctness. After one warm-up per revision, it samples the solver's `Run Time advance` with baseline and candidate order alternating. The benchmark disables plotfiles and checkpoints and verifies the configured number of coarse steps. It reports the median of each side, the change in seconds, and the change as a percentage of the baseline median.

A positive percentage is a slowdown and a negative percentage is a speedup. By default, a slowdown greater than 10% fails. Use `--repeats` (default 5) and `--max-slowdown` to tune the gate. Calibrate on a quiet dedicated host by comparing the same SHA repeatedly and checking the spread in the raw samples. Use the same host, CPU allocation, GPU, and compiler for both revisions. Short runs and shared hosts can yield noisy estimates.

## Read the JSON report

Each invocation creates a unique directory under `tst/regtest/run/results/` by default. The terminal prints the full path to its `report.json`. Open it in an editor or inspect it from the shell:

```sh
python3 -m json.tool /path/to/report.json
jq '{status, revisions, host}' /path/to/report.json
jq '.cases[] | {case, status, correctness: .correctness.status,
    performance: .performance.status, slowdown_pct: .performance.delta_percent}' /path/to/report.json
jq '.cases[] | select(.status == "FAIL")' /path/to/report.json
```

- `schema_version` identifies the report format. `status` is the overall result. It is `FAIL` when any required check fails, `PASS` when at least one case passes and none fail, and `SKIP` when every selected case was skipped. The runner exits with 1 on failure and 0 on pass or skip. Invalid CLI arguments exit with 2.
- `revisions` gives the resolved commit SHAs or `worktree` for the working copy. `worktree_head` records that copy's parent context when applicable. `settings`, `host`, and `dependency_source` identify the invocation and dependency path.
- Each entry in `cases` has a `case` name, overall `status`, and stage results. `build.base` and `build.candidate` identify the build result and log directory. Top-level `error` indicates a setup failure before the case matrix completed. A missing stage or `NOT_RUN` means that stage did not run.
- `correctness.plot` records final time, step counts, and field names. `correctness.field_errors` maps field names to `absolute` and `relative` maximum-norm errors. `largest_absolute_error_field` identifies the field with the largest absolute error; check each field's own units and both tolerances when diagnosing failures. `correctness.log` points to the full `fcompare` output. Stage `reason` fields identify failures that occurred before comparison.
- `performance.samples_seconds` lists individual samples by revision. `median_seconds` gives the two medians. `delta_seconds` and `delta_percent` are candidate minus baseline. For example, baseline `2.50` and candidate `2.63` give `delta_seconds: 0.13` and `delta_percent: 5.2`, a pass under the default 10% threshold.

Archive the report directory as a unit. It contains the staged inputs, build logs, solver logs, final smoke plotfiles, and comparator logs. Each command log starts with its argument list. Build directories are temporary, so rebuild with the same revisions and case selection when you need the executable.

## Before and after merging

Before merging, fetch both Git revisions and pass the target branch SHA as `--base` and the proposed merge result as `--candidate`. Run the correctness check as an ordinary merge check. For performance gating, run `--benchmark` on the same dedicated machine for both revisions.

After merging, use the previous target branch SHA as `--base` and the new target branch SHA as `--candidate`. The same commands work on an AWS instance with the dependencies provisioned. Save the two SHAs and upload the full report directory as a CI artifact. In a GPU job, use `--require-cuda` so missing GPU support fails the job.
