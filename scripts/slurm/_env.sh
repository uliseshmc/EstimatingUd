#!/bin/bash
# Sourced by every SLURM wrapper in this folder and in by_chromosome/ after the #SBATCH header.
# Activates the single project environment (Udenv), moves to the submission
# directory (the repo root), and maps the array task ID to a chromosome.
set -euo pipefail

module load micromamba/2.0.2-2 2>/dev/null || true
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
MAMBA_EXE="${MAMBA_EXE:-$(command -v micromamba || echo /opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba)}"
eval "$("$MAMBA_EXE" shell hook --shell bash)"
micromamba activate Udenv
command -v ud >/dev/null || { echo "ud is not on PATH: run 'pip install -e .' inside Udenv" >&2; exit 1; }

# sbatch copies the script to its spool dir, so $0 is useless; SLURM_SUBMIT_DIR is where sbatch ran
cd "${SLURM_SUBMIT_DIR:-$PWD}"
# fall back to <repo>/.env when the data root is not exported (same rule as estimating_ud.config)
if [ -z "${DATA_HUMCHIMPORANGOR114:-}" ] && [ -f .env ]; then
    set -a; . ./.env; set +a
fi
: "${DATA_HUMCHIMPORANGOR114:?export DATA_HUMCHIMPORANGOR114=<alignment download root> before sbatch}"

CHROMOSOMES=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y)
TASK_ID="${SLURM_ARRAY_TASK_ID:?must run as an array job (sbatch --array=1-24)}"
if (( TASK_ID < 1 || TASK_ID > ${#CHROMOSOMES[@]} )); then
    echo "Invalid SLURM_ARRAY_TASK_ID: $TASK_ID" >&2
    exit 1
fi
CHROMOSOME="${CHROMOSOMES[$((TASK_ID - 1))]}"
# Optional region selection for the stage wrappers (03, 04), e.g.
#     REGIONS="utr5 utr3 introns" scripts/submit.sh scripts/slurm/by_chromosome/04_fit.sh
# Unset or empty means every region of the stage. Use as ${REGION_ARGS[@]+"${REGION_ARGS[@]}"}.
REGION_ARGS=()
for region in ${REGIONS:-}; do
    REGION_ARGS+=(--region "$region")
done
# Optional gap flank of stage 3 for the wrappers 03, 04 and 05 (alignment columns removed on each
# side of every gap of a non-cds fragment), e.g.
#     GAP_FLANK=10 scripts/submit.sh scripts/slurm/by_chromosome/03_filter_noncds.sh
# Unset or empty means the default of ud (6). Use the same value for the three wrappers: it names
# the files each one reads and writes. Use as ${GAP_FLANK_ARGS[@]+"${GAP_FLANK_ARGS[@]}"}.
GAP_FLANK_ARGS=()
if [ -n "${GAP_FLANK:-}" ]; then
    GAP_FLANK_ARGS=(--gap-flank "$GAP_FLANK")
fi
echo "$(date '+%F %T') host=$(hostname) env=Udenv chromosome=$CHROMOSOME data_root=$DATA_HUMCHIMPORANGOR114 regions=${REGIONS:-all} gap_flank=${GAP_FLANK:-default}"
