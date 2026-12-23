#!/usr/bin/env bash
#SBATCH --account=def-fouimet
#SBATCH --job-name=csda_wishart
#SBATCH --dependency=singleton
#SBATCH --time=4-00:00:00
#SBATCH --nodes=20
#SBATCH --ntasks=20
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --mem=240G
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
set -eo pipefail
: "${SLURM_JOB_ID:?Use sbatch from the project root}"
cd -- "${SLURM_SUBMIT_DIR:?}"
module load StdEnv/2023 r/4.3.1
set -u
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
export PROFILE="${PROFILE:-production}" RUN="${RUN:-study_${PROFILE:-production}}"
nodes=${SLURM_JOB_NUM_NODES:?}
cpus=${SLURM_CPUS_PER_TASK:?}
[[ $SLURM_NTASKS == "$nodes" && $PROFILE =~ ^(production|smoke|pilot)$ ]]
[[ $RUN =~ ^[A-Za-z0-9][A-Za-z0-9_-]{0,59}$ && ! -L results/$RUN ]]
if [[ $PROFILE == production ]]; then
    [[ $nodes == 20 && $cpus == 64 ]] || { echo "Expected 20 x 64"; exit 2; }
fi
start=${SLURM_JOB_START_TIME:-$(date +%s)}
end=${SLURM_JOB_END_TIME:-}
if [[ ! $end =~ ^[1-9][0-9]+$ ]]; then
    clock=$(squeue -h -j "$SLURM_JOB_ID" -o '%L' | tr -d '[:space:]')
    [[ $clock =~ ^(([0-9]+)-)?(([0-9]+):)?([0-9]+):([0-9]+)$ ]] || exit 2
    end=$(( $(date +%s) + 86400*10#${BASH_REMATCH[2]:-0} + 3600*10#${BASH_REMATCH[4]:-0} + 60*10#${BASH_REMATCH[5]} + 10#${BASH_REMATCH[6]} ))
fi
if (( end > start + 345600 )); then end=$((start+345600)); fi
reserve=$(( (end-start)/5 ))
if (( reserve > 14400 )); then reserve=14400; fi
export SAMPLE_END=$((end-reserve)) REDUCE_END=$((end-reserve/4))
run_ranks() {
    local phase=$1 cutoff=$2 minleft
    minleft=$(( (cutoff-$(date +%s))/60 ))
    (( minleft >= 1 )) || return 75
    srun --nodes="$nodes" --ntasks="$nodes" --ntasks-per-node=1 --cpus-per-task="$cpus" \
        --export=ALL --cpu-bind=cores --kill-on-bad-exit=0 --wait=0 --time="$minleft" \
        --output="csda-%j-$phase-%t.out" --error="csda-%j-$phase-%t.err" \
        bash batchtools.slurm.tmpl "$phase"
}
Rscript --vanilla run.R prepare
FAST_ONLY=0 bash build.sh
if [[ ! -s results/$RUN/plan.rds ]]; then
    run_ranks benchmark "$SAMPLE_END"
    Rscript --vanilla run.R plan
fi
rc=0
run_ranks simulate "$SAMPLE_END" || rc=$?
run_ranks reduce "$REDUCE_END" || rc=$?
Rscript --vanilla run.R report || rc=$?
exit "$rc"
