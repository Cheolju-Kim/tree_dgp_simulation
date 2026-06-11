#!/bin/bash -l
#$ -N mltree_mc
#$ -cwd
#$ -j y
#$ -V
#$ -l h_rt=24:00:00
#$ -pe omp 14
#$ -m ea
#$ -M cheolju@bu.edu

module load R/4.3.1

mkdir -p results/scc

export MC_REP="${MC_REP:-200}"
export MC_B="${MC_B:-199}"
export MC_N="${MC_N:-500}"
export MC_M="${MC_M:-5}"
export MC_MIN_OBS="${MC_MIN_OBS:-75}"
export MC_TRM="${MC_TRM:-0.15}"
export MC_CORES="${MC_CORES:-${NSLOTS:-1}}"
export MC_SEED="${MC_SEED:-20260611}"

export MC_DELTAS="${MC_DELTAS:-0}"
export MC_RHOS="${MC_RHOS:-0.6}"
export MC_DEPTHS="${MC_DEPTHS:-2}"

safe_delta=$(echo "${MC_DELTAS}" | tr ',.' '__')
safe_rho=$(echo "${MC_RHOS}" | tr ',.' '__')
safe_depth=$(echo "${MC_DEPTHS}" | tr ',.' '__')
job_tag="job${JOB_ID:-manual}"
cell_tag="delta${safe_delta}_rho${safe_rho}_depth${safe_depth}_${job_tag}"

export MC_OUT="${MC_OUT:-results/scc/tree_dgp_${cell_tag}.txt}"
export MC_RAW_OUT="${MC_RAW_OUT:-results/scc/tree_dgp_raw_${cell_tag}.txt}"

echo "Running mltree Monte Carlo on SCC"
echo "MC_REP=${MC_REP} MC_B=${MC_B} MC_N=${MC_N} MC_M=${MC_M}"
echo "MC_DELTAS=${MC_DELTAS} MC_RHOS=${MC_RHOS} MC_DEPTHS=${MC_DEPTHS}"
echo "MC_CORES=${MC_CORES} MC_SEED=${MC_SEED}"
echo "MC_OUT=${MC_OUT}"
echo "MC_RAW_OUT=${MC_RAW_OUT}"

Rscript run_montecarlo_tree_dgp.R
