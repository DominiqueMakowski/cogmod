#!/usr/bin/env bash
# run.sh -- the sigmandt fits on Artemis (../README.md). Run prep.R first.
#
#   ./run.sh push            push/ -> the cluster
#   ./run.sh smoke [cell]    one cell (default 9, a DDM-4), 200 + 50 iterations,
#                            waited on; its rows are cleared by a full submit.
#                            Fewer than 150 warmup iterations never adapt the
#                            metric, and a sigmandt cell then takes hours
#   ./run.sh submit [range]  the array (default all), ST_MAX cells at a time (32)
#   ./run.sh queue
#   ./run.sh pull            results back into results/cells/, for summarise.R
#
# One fit of 4 chains on 4 whole cores per cell; each compiles its own model on
# its own node. The library is the nutpie experiment's (brms 2.23.1), ahead of
# the production one; neither is written to. artemis-rtx-01 (CmdStan 5x
# slow) and the general-01/-02 VMs are excluded. The VPN must be up, and sshd
# rate-limits bursts of logins: one connection per command.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ALIAS="${ST_HPC_ALIAS:-artemis}"
REMOTE="${ST_REMOTE:-/mnt/lustre/users/psych/dmm56/cogmod_sigmandt}"
SCRATCH="${ST_SCRATCH:-/mnt/lustre/scratch/psych/dmm56/cogmod_sigmandt}"
LIB="${ST_LIB:-/mnt/lustre/users/psych/dmm56/cogmod_nutpie/R_libs}"
PROD_LIB="${ST_PROD_LIB:-/mnt/lustre/users/psych/dmm56/cluster_R_libs/x86_64-pc-linux-gnu-library/4.3}"
R_MODULE="${ST_R_MODULE:-CmdStanR/0.7.1-foss-2023a-R-4.3.2}"
EB="${ST_EB_MODULES:-/mnt/shared/easybuild/modules/all}"
EXCLUDE="${ST_EXCLUDE:-artemis-rtx-01,artemis-general-01,artemis-general-02}"
MAX="${ST_MAX:-32}"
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
    remote "cd $REMOTE && srun --partition=short --time=00:30:00 $RES bash -c 'export ${EXPORTS//,/ } ST_WORK=$SCRATCH/smoke${2:-9} TMPDIR=$SCRATCH/smoke${2:-9}; mkdir -p \$ST_WORK; . /etc/profile.d/lmod.sh; module use \$ST_EB_MODULES; module load \$ST_R_MODULE; export R_LIBS=\$ST_LIB:\$ST_PROD_LIB; Rscript fit_cell.R ${2:-9} 200 50'" ;;
  submit)
    # a full submit starts from an empty results folder; a range keeps the rest
    [ -n "${2:-}" ] || remote "rm -f $REMOTE/results/*.csv $REMOTE/results/*.rds"
    remote "cd $REMOTE && mkdir -p results && sbatch --array=${2:-1-$(n_cells)}%${MAX} --partition=general $RES --time=${ST_TIME:-08:00:00} --job-name=cogmod_sigmandt --output=$SCRATCH/st_%A_%a.out --error=$SCRATCH/st_%A_%a.err --chdir=$REMOTE --export=ALL,$EXPORTS task.slurm" ;;
  queue) remote "squeue -u \$USER -n cogmod_sigmandt; ls $REMOTE/results | grep -c '^fit_'" ;;
  pull)
    mkdir -p "$HERE/../results/cells"
    remote "cd $REMOTE/results && tar -cf - ." | tar -C "$HERE/../results/cells" -xf - ;;
  *) sed -n '2,10p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//' ;;
esac
