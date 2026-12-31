#!/bin/bash
# One array task of the DDM-7 recovery study: row SLURM_ARRAY_TASK_ID of cells.csv,
# compiled and sampled in its own scratch directory.
idx="${SLURM_ARRAY_TASK_ID:-1}"
work="${ST_SCRATCH}/work/${SLURM_ARRAY_JOB_ID:-0}_${idx}"
echo "Running on $(hostname) at $(date '+%Y-%m-%d %H:%M:%S'): cell ${idx}"
[ -n "${LMOD_CMD:-}" ] || [ ! -f /etc/profile.d/lmod.sh ] || . /etc/profile.d/lmod.sh
module use "${ST_EB_MODULES}"
module load "${ST_R_MODULE}"
export R_LIBS="${ST_LIB}:${ST_PROD_LIB}${R_LIBS:+:$R_LIBS}"
rm -rf "$work" && mkdir -p "$work" || exit 1
export ST_WORK="$work" TMPDIR="$work"
Rscript "${ST_DIR}/fit_cell.R" "$idx"
status=$?
echo "FINISHED at $(date '+%Y-%m-%d %H:%M:%S') with status $status"
rm -rf "$work"
exit $status
