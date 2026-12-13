#!/usr/bin/env bash
#SBATCH --job-name=s4_design
#SBATCH --partition=day
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=08:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# cd /nfs/roberts/project/pi_fl426/hw575/Dec_semi_design/simulation
# bash run_simulation.sh
set -euo pipefail
mode=${1:-submit}

load_r() {
    if type module >/dev/null 2>&1; then
        module load "${SIM_R_MODULE:-R/4.4.1-foss-2022b}" || return 1
    fi
    command -v Rscript >/dev/null || { echo "Rscript is unavailable." >&2; return 1; }
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
}

# install missing packages once, before submitting workers
prepare_packages() {
    Rscript --vanilla - <<'RSCRIPT'
required <- c("nloptr", "ggplot2", "RColorBrewer")
available <- function(pkg) {
    requireNamespace(pkg, quietly = TRUE) &&
        (pkg != "ggplot2" || utils::packageVersion(pkg) >= "3.4.0")
}
missing <- required[!vapply(required, available, logical(1))]
if (length(missing)) {
    paths <- strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1L]]
    if (!length(paths) || !nzchar(paths[1L])) stop("Set R_LIBS_USER to your personal R library.")
    personal <- path.expand(paths[1L])
    if (!dir.exists(personal) && !dir.create(personal, recursive = TRUE))
        stop("Could not create the personal R library: ", personal)
    .libPaths(c(personal, .libPaths()))
    utils::install.packages(missing, lib = personal, dependencies = NA,
                            repos = Sys.getenv("SIM_CRAN_REPO", "https://cloud.r-project.org"))
}
RSCRIPT
    Rscript --vanilla -e 'stopifnot(requireNamespace("nloptr", quietly=TRUE),
        requireNamespace("ggplot2", quietly=TRUE), utils::packageVersion("ggplot2") >= "3.4.0",
        requireNamespace("RColorBrewer", quietly=TRUE))'
}

if [[ "$mode" == submit ]]; then
    project_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
    cd "$project_dir"
    command -v sbatch >/dev/null || { echo "Run this command on a Slurm login node." >&2; exit 1; }
    for file in utils_design.R utils_estimation.R simulation.R simulation_designs.R collect.R; do
        [[ -r "$file" ]] || { echo "Missing input: $project_dir/$file" >&2; exit 1; }
    done
    export SIM_PROJECT_DIR="$project_dir" SIM_I=100
    export SIM_RUN_DIR="${SIM_RUN_DIR:-$project_dir/results}"
    mkdir -p -- "$SIM_RUN_DIR"
    if [[ -n "$(find "$SIM_RUN_DIR" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
        echo "Existing results or work in progress in $SIM_RUN_DIR. Use an empty folder to launch a new study." >&2
        exit 1
    fi
    export SIM_RUN_DIR="$(cd -- "$SIM_RUN_DIR" && pwd -P)"
    load_r
    prepare_packages
    mkdir -- "$SIM_RUN_DIR/.work"
    options=(--parsable --export=ALL --chdir="$project_dir")
    launcher="$project_dir/run_simulation.sh"
    if ! prepare=$(sbatch "${options[@]}" --job-name=s4_prepare "$launcher" prepare); then
        rmdir -- "$SIM_RUN_DIR/.work"
        exit 1
    fi
    prepare=${prepare%%;*}
    printf 'Design preparation job %s will write the rollout figures to %s/Revision_Figures\n' "$prepare" "$project_dir"
    if ! array=$(sbatch "${options[@]}" --array=1-50 --dependency="afterok:$prepare" \
        --kill-on-invalid-dep=yes "$launcher" run); then
        printf 'Array submission failed. Design preparation job %s was submitted.\n' "$prepare" >&2
        exit 1
    fi
    array=${array%%;*}
    printf 'Simulation array %s submitted (50 jobs, 40 replications each).\n' "$array"
    if ! collect=$(sbatch "${options[@]}" --job-name=s4_collect --dependency="afterok:$array" \
        --kill-on-invalid-dep=yes --time=01:00:00 "$launcher" collect); then
        printf 'Collector submission failed. After array %s succeeds, run:\n' "$array" >&2
        printf '  cd %q && SIM_RUN_DIR=%q Rscript --vanilla collect.R\n' "$project_dir" "$SIM_RUN_DIR" >&2
        exit 1
    fi
    printf 'Collection job %s will write the figures, table, and summaries to %s\n' "${collect%%;*}" "$SIM_RUN_DIR"
    exit 0
fi

# slurm runs a spooled copy of this script
cd "${SIM_PROJECT_DIR:?Launch with bash run_simulation.sh}"
: "${SIM_RUN_DIR:?Missing result directory}"
case "$mode" in
    prepare) args=(simulation.R prepare); tag="prepare" ;;
    run)     task=${SLURM_ARRAY_TASK_ID:?Missing array index}
             args=(simulation.R run "$task"); tag="batch_$task" ;;
    collect) args=(collect.R); tag="collect" ;;
    *)       echo "Unknown stage: $mode" >&2; exit 1 ;;
esac
# keep diagnostics for failed jobs
failure="$SIM_RUN_DIR/.work/failure_${tag}.txt"
diagnostic=$(mktemp "${TMPDIR:-/tmp}/s4_${tag}.XXXXXXXX")
trap 'rm -f -- "$diagnostic"' EXIT
rm -f -- "$failure"
run_stage() {
    load_r || return 1
    Rscript --vanilla "${args[@]}" || return 1
    if [[ "$mode" == prepare ]]; then
        Rscript --vanilla simulation_designs.R
    fi
}
if ! run_stage >"$diagnostic" 2>&1; then
    mkdir -p -- "$SIM_RUN_DIR/.work"
    cp -- "$diagnostic" "$failure"
    exit 1
fi
