# BU SCC Workflow for Pure Synthetic mltree Monte Carlo

This follows the older `cv_simulation` SCC workflow: submit many small `qsub`
jobs, each responsible for one or a few Monte Carlo cells, then combine the
outputs.

## 1. Setup on SCC

Clone or pull the project on SCC.

```bash
cd ~
mkdir -p mltree_mc_work
cd mltree_mc_work
git clone <your-repo-url>
cd <repo>
```

If already cloned:

```bash
cd ~/mltree_mc_work/<repo>
git pull
```

Smoke test interactively:

```bash
module load R/4.3.1
MC_REP=2 MC_B=3 MC_N=120 MC_MIN_OBS=25 MC_CORES=1 \
MC_DELTAS=0 MC_RHOS=0.6 MC_DEPTHS=2 \
Rscript run_montecarlo_tree_dgp.R
```

## 2. Submit One Cell

Each job should usually run one `(delta, rho, max_depth)` cell.

```bash
qsub -v MC_REP=200,MC_B=199,MC_SEED=101,MC_DELTAS=0,MC_RHOS=0.6,MC_DEPTHS=2 \
  scc/run_montecarlo_tree_dgp.qsub.sh
```

Outputs go to:

```text
results/scc/tree_dgp_*.txt
results/scc/tree_dgp_raw_*.txt
```

The raw file has one row per Monte Carlo replication and is preferred for exact
combination.

## 3. Suggested Pilot Grid

Start with the central correlation and all depths.

```bash
for d in 0 1 1.5; do
  for depth in 2 3 4; do
    qsub -v MC_REP=200,MC_B=199,MC_SEED=$((1000 + depth)),MC_DELTAS=${d},MC_RHOS=0.6,MC_DEPTHS=${depth} \
      scc/run_montecarlo_tree_dgp.qsub.sh
  done
done
```

## 4. Full Grid

This submits one job per cell: 4 deltas by 4 rhos by 3 depths.

```bash
seed=2000
for d in 0 0.5 1 1.5; do
  for rho in 0 0.3 0.6 0.9; do
    for depth in 2 3 4; do
      seed=$((seed + 1))
      qsub -v MC_REP=200,MC_B=199,MC_SEED=${seed},MC_DELTAS=${d},MC_RHOS=${rho},MC_DEPTHS=${depth} \
        scc/run_montecarlo_tree_dgp.qsub.sh
    done
  done
done
```

If a cell is too slow, split it into several chunks by lowering `MC_REP` and
changing `MC_SEED`; the combine script will merge raw replication files.

Example split cell:

```bash
for seed in 3101 3102 3103 3104; do
  qsub -v MC_REP=50,MC_B=199,MC_SEED=${seed},MC_DELTAS=1,MC_RHOS=0.6,MC_DEPTHS=3 \
    scc/run_montecarlo_tree_dgp.qsub.sh
done
```

## 5. Monitor and Combine

Monitor jobs:

```bash
qstat -u $USER
```

Combine finished chunks:

```bash
Rscript combine_montecarlo_tree_dgp_chunks.R --input=results/scc --out=results/scc_combined
```

Combined outputs:

```text
results/scc_combined/montecarlo_tree_dgp_combined.tsv
results/scc_combined/montecarlo_tree_dgp_combined.csv
results/scc_combined/montecarlo_tree_dgp_raw_combined.tsv
```
