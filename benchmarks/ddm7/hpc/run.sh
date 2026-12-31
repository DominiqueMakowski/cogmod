#!/usr/bin/env bash
# run.sh -- the DDM-7 recovery study on Artemis (../README.md). Run prep.R first.
#
#   ./run.sh push            push/ -> the cluster
#   ./run.sh smoke [cell]    one cell (default 10) on 400 of its trials, 200 + 50
#                            iterations, waited on; a full submit clears it.
#                            Fewer than 150 warmup iterations never adapt the
#                            metric, and a cell then takes hours
#   ./run.sh submit [a-b]    those cells (default all), as two arrays of ST_MAX
#                            (16) at a time: the multilevel `people` fits go to
#                            the `long` partition with 16 h, since `general`
#                            stops at 8 h; the rest go there. 1-90 is the whole
#                            design with half the data sets
#   ./run.sh queue
#   ./run.sh pull            results back into results/recovery/, for summarise.R
#
# One fit of 4 chains on 4 whole cores per cell; each compiles its own model on
# its own node. Library, excluded nodes and pitfalls are those of
# ../../ddm_sigmandt/hpc/run.sh. The VPN must be up, and sshd rate-limits bursts
# of logins: one connection per command.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ALIAS="${ST_HPC_ALIAS:-artemis}"
REMOTE="${ST_REMOTE:-/mnt/lustre/users/psych/dmm56/cogmod_ddm7}"
SCRATCH="${ST_SCRATCH:-/mnt/lustre/scratch/psych/dmm56/cogmod_ddm7}"
LIB="${ST_LIB:-/mnt/lustre/users/psych/dmm56/cogmod_nutpie/R_libs}"
PROD_LIB="${ST_PROD_LIB:-/mnt/lustre/users/psych/dmm56/cluster_R_libs/x86_64-pc-linux-gnu-library/4.3}"
R_MODULE="${ST_R_MODULE:-CmdStanR/0.7.1-foss-2023a-R-4.3.2}"
EB="${ST_EB_MODULES:-/mnt/shared/easybuild/modules/all}"
EXCLUDE="${ST_EXCLUDE:-artemis-rtx-01,artemis-general-01,artemis-general-02}"
MAX="${ST_MAX:-16}"
SSH=ssh
[ -x /c/Windows/System32/OpenSSH/ssh.exe ] && SSH=/c/Windows/System32/OpenSSH/ssh.exe
remote() { "$SSH" -o BatchMode=yes "$ALIAS" "$@"; }
EXPORTS="ST_DIR=${REMOTE},ST_SCRATCH=${SCRATCH},ST_EB_MODULES=${EB},ST_R_MODULE=${R_MODULE},ST_LIB=${LIB},ST_PROD_LIB=${PROD_LIB}"
RES="--nodes=1 --ntasks=1 --cpus-per-task=4 --hint=nomultithread --mem=8G --exclude=${EXCLUDE}"
n_cells() { tail -n +2 "$HERE/push/cells.csv" | wc -l | tr -d ' '; }

case "${1:-}" in
  push)
    sed -i 's/\r$//' "$HERE"/push/*.R "$HERE"/push/*.slurm "$HERE"/push/*.csv
    tar -C "$HERE/push" -cf - . | remote "mkdir -p $REMOTE $SCRATCH && rm -rf $REMOTE/tree && tar -C $REMOTE -xf - && chmod +x $REMOTE/task.slurm" ;;
  smoke)
    remote "cd $REMOTE && srun --partition=short --time=00:30:00 $RES bash -c 'export ${EXPORTS//,/ } ST_TRIALS=400 ST_WORK=$SCRATCH/smoke${2:-10} TMPDIR=$SCRATCH/smoke${2:-10}; mkdir -p \$ST_WORK; . /etc/profile.d/lmod.sh; module use \$ST_EB_MODULES; module load \$ST_R_MODULE; export R_LIBS=\$ST_LIB:\$ST_PROD_LIB; Rscript fit_cell.R ${2:-10} 200 50'" ;;
  submit)
    # a full submit starts from an empty results folder; a range keeps the rest
    [ -n "${2:-}" ] || remote "rm -f $REMOTE/results/*.csv $REMOTE/results/*.rds"
    span="${2:-1-$(n_cells)}"
    rows() { awk -F, -v lo="${span%-*}" -v hi="${span#*-}" -v want="$1" 'NR > 1 { i = NR - 1; p = ($1 ~ /people/); if (i >= lo && i <= hi && p == want) printf "%s%d", (k++ ? "," : ""), i }' "$HERE/push/cells.csv"; }
    sub() { echo "sbatch --array=$1%${MAX} --partition=$2 $RES --time=$3 --job-name=cogmod_ddm7 --output=$SCRATCH/d7_%A_%a.out --error=$SCRATCH/d7_%A_%a.err --chdir=$REMOTE --export=ALL,$EXPORTS task.slurm"; }
    cmd="cd $REMOTE && mkdir -p results"
    for g in "0 general 08:00:00" "1 long 16:00:00"; do
      set -- $g; r="$(rows "$1")"; [ -z "$r" ] || cmd="$cmd && $(sub "$r" "$2" "$3")"
    done
    if [ -n "${ST_DRY:-}" ]; then echo "$cmd"; else remote "$cmd"; fi ;;
  queue) remote "squeue -u \$USER -n cogmod_ddm7; ls $REMOTE/results | grep -c '^fit_'" ;;
  pull)
    mkdir -p "$HERE/../results/recovery"
    remote "cd $REMOTE/results && tar -cf - ." | tar -C "$HERE/../results/recovery" -xf - ;;
  *) sed -n '2,13p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//' ;;
esac
