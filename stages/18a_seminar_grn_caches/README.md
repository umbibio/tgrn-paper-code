# Source data for the network-construction, parameter-sweep, Pareto-front and consensus panels

Stage folder: `stages/18a_seminar_grn_caches/`

This stage makes the source data of the supplementary figure panels on functional-network construction (`supp_cutrun_edges`) and on the parameter sweep, the Pareto front and the consensus network (`supp_sweep_consensus`). The data are small tables, one set for each section. The stage reads the stored grid networks, the stored consensus networks and the score tables. It does not build the networks again. It checks some numbers against the stored results. The word "seminar" in the folder names (`stages/18a_seminar_grn_caches/`, `data/reference/seminar/`) is historical: the files were first made for a seminar. It has no other meaning. The file prefix `grn_` is also historical.

## Run

Run stage 11 first. Stage 18a reads its result.

```bash
uv run python stages/11_pareto_front/run.py
uv run python stages/18a_seminar_grn_caches/run.py
uv run python stages/18a_seminar_grn_caches/verify.py
```

- Time: about 1 minute. Memory: about 2.4 GB at peak.
- Needs: the core part of the data and the result of stage 11. No R.
- Stages 17d and 18d read the results of this stage.

## Expected

`verify.py` prints `PASS`. It compares each of the 16 output files with the stored source data:

- Text, booleans and integers are identical.
- Floats agree to a relative difference of 1e-9.

The script lists the files with identical content and the files that differ only in the last digits of some numbers.

## Outputs

The stage writes to `outputs/18a_seminar_grn_caches/`. The file names are historical.

| File | Methods section | Contents |
|---|---|---|
| `grn_oat_sweep.csv` | "Functional-network construction" | Network size at each level of each threshold, with the other thresholds at the representative values |
| `grn_rep_tf_per_window.csv` | "Functional-network construction" | AP2XII-8 positive and negative edges in each window |
| `grn_rep_factor_window.csv` | "Functional-network construction" | Edges of each factor in each window |
| `grn_tf_de_gated.csv.gz` | "Functional-network construction" | AP2XII-8 DE gate and the edge rule applied by hand |
| `grn_tf_cnr_q0.075.csv.gz` | "Functional-network construction" | AP2XII-8 peak-gene table |
| `grn_tf_peaks_q0.075.csv.gz` | "Functional-network construction" | AP2XII-8 peaks |
| `grn_trim_MYB3_q0.075.csv` | "Functional-network construction" | MYB3 peak-gene table with the low-signal trim |
| `grn_s3_grid5.csv` | "Parameter sweep" | The 630 networks of the grid, with the front flag |
| `grn_s4_nb_rep.csv` | "Parameter sweep" | Agreement of the representative network with each grid neighbor (AMI) |
| `grn_s6_cons50_factor_window.csv`, `grn_s6_members.csv`, `grn_s6_summary.json`, `grn_s6_support_curve.csv`, `grn_s6_support_hist.csv`, `grn_s6_tf_window.npz`, `grn_s6_weight_sample.csv.gz` | "Consensus networks" | Consensus support, weights and summary |

## Inputs

Paths are in `data/`.

| Path | Contents |
|---|---|
| `grid5/runs/<run>/network_wide.csv.gz` | 76 grid networks: the 61 front networks and the one-at-a-time neighbors of the representative setting |
| `grid5/runs/<run>/params.json` | Run parameters of the 20 one-at-a-time networks |
| `grid5/runs/<run>/clusters/ml_rea_dtc_eunone_lkaverage_cons/labels.csv.gz` | Cluster labels of the representative network and its 7 neighbors |
| `grid5/scores.tsv`, `grid5/scores_grid.tsv` | Score tables of the grid |
| `fronts/front_rea.txt` | The 61 front networks |
| `consensus/front_rea__cons{33,50,67}/` | The consensus networks at 33%, 50% and 67% support, their records and the support table (50% only) |
| `cnr/network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz` | CUT&RUN peak-gene table at q = 0.075 |
| `cnr/peakcalls/2026-08-11_nodups_q0.075_fe1.0/AP2XII-8_CnR_Vs_IgG_CnR_peaks.narrowPeak` | AP2XII-8 peaks at q = 0.075 |
| `de/pooled20/AP2XII-8_RH.KD.2h.filtered10.annotations.nodupsPureCCA.de_pooled_time.csv.gz` | Pooled DE table of AP2XII-8 |
| `common/genes.tsv.gz` | Gene IDs and names |
| `outputs/11_pareto_front/fig3c_pareto_points.csv` | Front flags from stage 11 |

Only `verify.py` reads the stored source data in `reference/seminar/`.

## Method

The representative setting is q = 0.075, L = 0.25, P = 0.05 and c = 95. The [data guide](../../docs/DATA.md#network-thresholds) explains the thresholds. See the Methods, "Functional-network construction", "Parameter sweep" and "Consensus networks".

1. Network construction.
   1. For each level of each threshold, with the other thresholds at the representative values, count the edges, genes and factors of the stored network.
   2. Count the AP2XII-8 edges in each window of the representative network, and the edges of each factor in each window.
   3. Apply the edge rule to AP2XII-8 by hand. The DE gate is `p_adj` at most 0.05, absolute `Qbar` (logFC) at least L, detection at least P and absolute `t_pooled` at least 2. The peak gate keeps the peaks whose robust z of the fold enrichment is above the c trim. The weight is -`Qbar` x the normalized signal. The script stops if the result is not the stored AP2XII-8 network.
   4. For MYB3, mark the genes that the c = 95 trim removes and count the edges that each gene loses (c = 95 against c = 100).
2. Grid table. Join the two score tables for the REA clustering (seed 0). Read the thresholds from the run ID and check them against the recorded run parameters. Add the front flag from stage 11.
3. One-step stability. Compute the adjusted mutual information (AMI) between the clusters of the representative network and those of each grid neighbor, on the genes that both commit to a cluster. The minimum over the q, L and P neighbors must be the stored stability.
4. Consensus. For each edge, count the front networks that carry it (the support) and average its weight over them. The script stops if the support or the weights differ from the stored consensus networks at 33%, 50% and 67%. Then it writes these files:
   - the support histogram and the support curve
   - the member table
   - the edges of each factor in each window
   - a sample of 20,000 edge weights (random seed 0)
   - a summary and the AP2XII-8 detail for 2 to 3 h

## Notes for readers

The GO recall source data of the parameter-sweep section (the files `grn_s4_recall_*`) are not in this stage yet. They need the GO annotation and a large part of the network pipeline. A later stage will make them.
