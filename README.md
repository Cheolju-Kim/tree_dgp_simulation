# Pure Synthetic mltree Monte Carlo

Standalone simulation repository for testing the global no-tree diagnostic of the
multioutput linear model tree.

The DGP is a known three-leaf tree:

```text
leaf 1: x1 > 0.65
leaf 2: x1 <= 0.65 and x2 <= 0.50
leaf 3: x1 <= 0.65 and x2 > 0.50
```

The script estimates the full BIC-selected `mltree`, bootstraps under the
no-split null, and reports empirical size/power and tree recovery rates.

## Local Smoke Test

```bash
Rscript run_montecarlo_tree_dgp.R
```

For a fast smoke test:

```bash
MC_REP=2 MC_B=3 MC_N=120 MC_MIN_OBS=25 MC_CORES=1 \
MC_DELTAS=0 MC_RHOS=0.6 MC_DEPTHS=2 \
Rscript run_montecarlo_tree_dgp.R
```

## Main Variables

- `MC_REP`: Monte Carlo replications, default `200`.
- `MC_B`: bootstrap draws per replication, default `199`.
- `MC_N`: observations per synthetic sample, default `500`.
- `MC_M`: number of output equations, default `5`.
- `MC_DELTAS`: comma-separated effect sizes, default `0,0.5,1,1.5`.
- `MC_RHOS`: comma-separated cross-equation correlations, default `0,0.3,0.6,0.9`.
- `MC_DEPTHS`: comma-separated `max_depth` values, default `2,3,4`.
- `MC_CORES`: parallel workers.
- `MC_OUT`: summary output file.
- `MC_RAW_OUT`: optional raw replication output file.

## BU SCC

See [`scc/README_montecarlo_tree_dgp_scc.md`](scc/README_montecarlo_tree_dgp_scc.md).

Basic SCC submission:

```bash
qsub -v MC_REP=200,MC_B=199,MC_SEED=101,MC_DELTAS=0,MC_RHOS=0.6,MC_DEPTHS=2 \
  scc/run_montecarlo_tree_dgp.qsub.sh
```

Combine finished SCC chunks:

```bash
Rscript combine_montecarlo_tree_dgp_chunks.R --input=results/scc --out=results/scc_combined
```
