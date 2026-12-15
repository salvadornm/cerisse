#!/usr/bin/env bash
set -eo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 JOB_ID SOLVER {pilot|benchmark|full}" >&2
    exit 2
fi

job_id=$1
solver=$2
mode=$3
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
case "$solver" in
    /*) ;;
    *) solver="$PWD/$solver" ;;
esac
if [[ ! -f "$solver" || ! -x "$solver" ]]; then
    echo "Solver is missing or not executable: $solver" >&2
    exit 2
fi

overrides=()
case "$mode" in
    pilot) overrides=(max_step=200 amr.plot_int=100) ;;
    benchmark) overrides=(max_step=200 amr.plot_files_output=0) ;;
    full) ;;
    *) echo "Unknown run mode: $mode" >&2; exit 2 ;;
esac
if [[ ! -x "${CERISSE_CONDA_EXE:-}" ]]; then
    echo 'Set CERISSE_CONDA_EXE to the executable from your Conda installation.' >&2
    exit 2
fi

conda_hook=$("$CERISSE_CONDA_EXE" shell.bash hook)
eval "$conda_hook"
conda activate cuda12_dev

export OMP_NUM_THREADS=1
echo "Host=$(hostname) Conda=$CONDA_PREFIX CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset}"

run_dir=$(mktemp -d "$PWD/run-$job_id.XXXXXX")
cp inputs "$run_dir/inputs"
cd -- "$run_dir"
mkdir plot
printf 'Run directory: %s\nCommand:' "$run_dir"
printf ' %q' "$solver" inputs "${overrides[@]}"
printf '\n'

nvidia-smi --query-gpu=index,name,memory.total --format=csv
nvidia-smi --query-gpu=timestamp,index,name,utilization.gpu,memory.used,memory.total \
    --format=csv -l 1 > gpu.csv &
gpu_monitor=$!
trap 'kill "$gpu_monitor" 2>/dev/null || true; wait "$gpu_monitor" 2>/dev/null || true' EXIT

TIMEFORMAT='Solver elapsed: %3R seconds (includes initialization and enabled plot writes)'
time "$solver" inputs "${overrides[@]}"

