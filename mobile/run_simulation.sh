#!/usr/bin/env bash
#SBATCH --job-name=mobile_irt
#SBATCH --partition=day
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=08:00:00
set -euo pipefail

# bash run_simulation.sh submit
# bash run_simulation.sh local 2
mode=${1:-submit}
case "$mode" in
    run|collect) project_dir=${MOBILE_PROJECT_DIR:?Submit from the extracted project directory} ;;
    *) project_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P) ;;
esac
cd "$project_dir"
export MOBILE_PROJECT_DIR="$project_dir"

load_r() {
    if [[ -n "${MOBILE_R_MODULE:-}" ]]; then
        type module >/dev/null 2>&1 || { echo "Module command unavailable." >&2; return 1; }
        module load "$MOBILE_R_MODULE"
    elif ! command -v Rscript >/dev/null && type module >/dev/null 2>&1; then
        module load R/4.4.1-foss-2022b
    fi
    command -v Rscript >/dev/null || { echo "Rscript is unavailable. Load an R module or install R." >&2; return 1; }
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
}

check_inputs() {
    for file in simulation.R utils_design.R utils_estimation.R collect.R trial_data_mobile.rds; do
        [[ -r "$file" ]] || { echo "Missing $project_dir/$file" >&2; return 1; }
    done
    Rscript --vanilla - <<'RSCRIPT'
need <- c("nloptr", "ggplot2", "RColorBrewer")
missing <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install the missing R packages: ", paste(missing, collapse = ", "))
if (utils::packageVersion("ggplot2") < "3.4.0") stop("Update ggplot2 to version 3.4.0 or newer.")
RSCRIPT
}

worker() {
    local job="$1"
    mkdir -p -- "$MOBILE_RESULTS_DIR/.work"
    if command -v flock >/dev/null; then
        (
            flock -x 9
            Rscript --vanilla simulation.R "$job"
        ) 9>"$MOBILE_RESULTS_DIR/.work/batch_${job}.lock"
    else
        Rscript --vanilla simulation.R "$job"
    fi
}

case "$mode" in
    local)
        reps=${2:-2}
        [[ "$reps" =~ ^[1-9][0-9]*$ ]] || { echo "Expected a positive number of replications." >&2; exit 1; }
        export MOBILE_JOBS=1 MOBILE_PER_JOB="$reps"
        export MOBILE_RESULTS_DIR="${MOBILE_RESULTS_DIR:-$project_dir/results/local_$reps}"
        export MOBILE_FIGURE_DIR="${MOBILE_FIGURE_DIR:-$MOBILE_RESULTS_DIR/Revision_Figures}"
        load_r
        check_inputs
        worker 1
        Rscript --vanilla collect.R
        ;;
    submit)
        command -v sbatch >/dev/null || { echo "Submit from a Slurm login node, or run local mode." >&2; exit 1; }
        export MOBILE_JOBS="${MOBILE_JOBS:-50}" MOBILE_PER_JOB="${MOBILE_PER_JOB:-40}"
        [[ "$MOBILE_JOBS" =~ ^[1-9][0-9]*$ && "$MOBILE_PER_JOB" =~ ^[1-9][0-9]*$ ]] ||
            { echo "MOBILE_JOBS and MOBILE_PER_JOB must be positive integers." >&2; exit 1; }
        export MOBILE_RESULTS_DIR="${MOBILE_RESULTS_DIR:-$project_dir/results}"
        export MOBILE_FIGURE_DIR="${MOBILE_FIGURE_DIR:-$project_dir/Revision_Figures}"
        load_r
        check_inputs
        mkdir -p -- "$MOBILE_RESULTS_DIR/logs"
        options=(--parsable --export=ALL "--chdir=$project_dir")
        launcher="$project_dir/run_simulation.sh"
        array=$(sbatch "${options[@]}" "--array=1-$MOBILE_JOBS" \
                   "--output=$MOBILE_RESULTS_DIR/logs/array_%A_%a.log" "$launcher" run)
        array=${array%%;*}
        echo "Submitted simulation array $array ($MOBILE_JOBS batches of $MOBILE_PER_JOB replications)."
        collect=$(sbatch "${options[@]}" --job-name=mobile_collect "--dependency=afterok:$array" \
                    --kill-on-invalid-dep=yes --time=01:00:00 \
                    "--output=$MOBILE_RESULTS_DIR/logs/collect_%j.log" "$launcher" collect)
        echo "Submitted collector ${collect%%;*} for $MOBILE_RESULTS_DIR and $MOBILE_FIGURE_DIR/mobile.pdf."
        ;;
    run)
        load_r
        worker "${SLURM_ARRAY_TASK_ID:?Missing Slurm array task number}"
        ;;
    collect)
        load_r
        Rscript --vanilla collect.R
        ;;
    *)
        echo "Usage: bash run_simulation.sh [local N|submit]" >&2
        exit 1
        ;;
esac
