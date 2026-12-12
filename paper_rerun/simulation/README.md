# S1 pilot

The protocol is `dataset_screen/20261212_2332_ademp_protocol.md`. It supersedes the 2321 version, which had a seed collision.

## Before running

- **Pin the package.** Install batchmix from the tag you will cite. Run `export BATCHMIX_SHA=$(git -C /path/to/batchmix rev-parse HEAD)` so every result file records the commit (read by 20261212_2350_s1_replicate.R and later).
- **Install ComBat.** It needs Bioconductor sva: `BiocManager::install("sva")`.
- **Resolve or accept the placeholders marked OPEN** in the replicate script: the class split, the D8 class-mean gap, and the log-Poisson rates. The pilot can run on them; the main run cannot.

## Pilot

The pilot is 20 replicates per scenario, using seeds the main run never uses. Each scenario is independent, so run one job per scenario:

    for id in D1 D2 D3 D4 D5 D6 D7 D8 D9; do
      Rscript <latest>_s1_replicate.R $id 9001-9020 pilot_out &
    done
    wait
    Rscript <latest>_s1_pilot_summary.R pilot_out pilot_summary/<stamp>

The summary prints any scenario and method with median bulk ESS below 400 (raise `n_iter` and rerun), failed or errored fits, the paired Brier SD, and the resulting `n_sim`. It also projects the compute for the main run.

The output files are never overwritten. The replicate script skips any replicate whose file already exists, so an interrupted job can simply be restarted. The summary script refuses to reuse a prefix.

## What the smoke tests showed (one replicate each, default settings)

- **D1 (P = 2).** All six mixture fits passed the convergence rule: R̂ 1.00, bulk ESS 1,200–1,900. About 270 s per replicate on one core.
- **D8 (P = 15).** All six mixture fits failed it, including the mixtures with no batch term: bulk ESS 10–120 and R̂ up to 1.30 at 20,000 iterations. About 790 s per replicate. D8 and D9 will need far longer chains, or the paper must report the failure (protocol §6).
