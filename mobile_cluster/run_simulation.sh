#!/usr/bin/env bash
#SBATCH --job-name=mobile-cluster
#SBATCH --partition=day
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=08:00:00
set -euo pipefail

# bash run_simulation.sh submit
# bash run_simulation.sh local 2
mode=${1:-submit}
case "$mode" in
    run|collect) project_dir=${DYAD_PROJECT_DIR:?Submit from the extracted project directory} ;;
    *) project_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P) ;;
esac
cd "$project_dir"
export DYAD_PROJECT_DIR="$project_dir"

load_r() {
    if [[ -n "${DYAD_R_MODULE:-}" ]]; then
        type module >/dev/null 2>&1 || { echo "Module command unavailable." >&2; return 1; }
        module load "$DYAD_R_MODULE"
    elif ! command -v Rscript >/dev/null && type module >/dev/null 2>&1; then
        module load R
    fi
    command -v Rscript >/dev/null || { echo "Rscript is unavailable. Load an R module or install R." >&2; return 1; }
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
}

check_inputs() {
    for file in simulation.R utils_cluster_design.R utils_cluster_trial_covariance.R \
                utils_cluster_estimation.R collect.R draw_figure.R trial_data_mobile.rds; do
        [[ -r "$file" ]] || { echo "Missing $project_dir/$file" >&2; return 1; }
    done
    Rscript --vanilla - <<'RSCRIPT'
need <- c("nloptr", "ggplot2")
missing <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install the missing R packages: ", paste(missing, collapse = ", "))
if (utils::packageVersion("ggplot2") < "3.4.0") stop("Update ggplot2 to version 3.4.0 or newer.")
RSCRIPT
}

worker() {
    local job="$1"
    mkdir -p -- "$DYAD_OUTPUT_DIR/.work"
    if command -v flock >/dev/null; then
        (
            flock -x 9
            Rscript --vanilla simulation.R "$job"
        ) 9>"$DYAD_OUTPUT_DIR/.work/batch_${job}.lock"
    else
        Rscript --vanilla simulation.R "$job"
    fi
}

case "$mode" in
    local)
        reps=${2:-2}
        [[ "$reps" =~ ^[1-9][0-9]*$ ]] || { echo "Expected a positive number of replications." >&2; exit 1; }
        export DYAD_JOBS=1 DYAD_REPS_PER_JOB="$reps"
        export DYAD_OUTPUT_DIR="${DYAD_OUTPUT_DIR:-$project_dir/results/local_$reps}"
        export DYAD_FIGURE_DIR="${DYAD_FIGURE_DIR:-$DYAD_OUTPUT_DIR/Revision_Figures}"
        load_r
        check_inputs
        worker 1
        Rscript --vanilla collect.R
        ;;
    submit)
        command -v sbatch >/dev/null || { echo "Submit from a Slurm login node, or run local mode." >&2; exit 1; }
        export DYAD_JOBS="${DYAD_JOBS:-50}" DYAD_REPS_PER_JOB="${DYAD_REPS_PER_JOB:-40}"
        [[ "$DYAD_JOBS" =~ ^[1-9][0-9]*$ && "$DYAD_REPS_PER_JOB" =~ ^[1-9][0-9]*$ ]] ||
            { echo "DYAD_JOBS and DYAD_REPS_PER_JOB must be positive integers." >&2; exit 1; }
        export DYAD_OUTPUT_DIR="${DYAD_OUTPUT_DIR:-$project_dir/results}"
        export DYAD_FIGURE_DIR="${DYAD_FIGURE_DIR:-$project_dir/Revision_Figures}"
        load_r
        check_inputs
        mkdir -p -- "$DYAD_OUTPUT_DIR/logs"
        options=(--parsable --export=ALL "--chdir=$project_dir")
        launcher="$project_dir/run_simulation.sh"
        array=$(sbatch "${options[@]}" "--array=1-$DYAD_JOBS" \
                   "--output=$DYAD_OUTPUT_DIR/logs/array_%A_%a.log" "$launcher" run)
        array=${array%%;*}
        echo "Submitted simulation array $array ($DYAD_JOBS batches of $DYAD_REPS_PER_JOB replications)."
        collect=$(sbatch "${options[@]}" --job-name=mobile-cluster_collect "--dependency=afterok:$array" \
                    --kill-on-invalid-dep=yes --time=01:00:00 \
                    "--output=$DYAD_OUTPUT_DIR/logs/collect_%j.log" "$launcher" collect)
        echo "Submitted collector ${collect%%;*} for $DYAD_OUTPUT_DIR and $DYAD_FIGURE_DIR/mobile_cluster.pdf."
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
