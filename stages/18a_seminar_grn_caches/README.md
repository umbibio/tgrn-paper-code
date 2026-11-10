# Stage 18a: network caches of the SM6 and SM7 panels

This stage makes the small tables that the SM6 and SM7 panels read. It reads the stored grid networks, the stored consensus networks and the score tables. It runs no network step again. It also checks some numbers against the stored results.

## Inputs

| Path | Contents |
|---|---|
| `data/grid5/runs/<run>/network_wide.csv.gz` | 76 grid networks: the 61 `front_rea` members and the one-at-a-time neighbours of the representative setting |
| `data/grid5/runs/<run>/params.json` | Run parameters of the 20 one-at-a-time networks |
| `data/grid5/runs/<run>/clusters/ml_rea_dtc_eunone_lkaverage_cons/labels.csv.gz` | REA cluster labels of the representative network and its 7 neighbours |
| `data/grid5/scores.tsv`, `data/grid5/scores_grid.tsv` | Score tables of the grid (also inputs of stage 11) |
| `data/fronts/front_rea.txt` | The 61 front members |
| `data/consensus/front_rea__cons{33,50,67}/` | Consensus networks, consensus records and the support table (50 % only) |
| `data/cnr/network_CnR_2026-08-11_nodups_q0.075_fe1.0.csv.gz` | CUT&RUN peak-gene table at q = 0.075 |
| `data/cnr/peakcalls/2026-08-11_nodups_q0.075_fe1.0/AP2XII-8_CnR_Vs_IgG_CnR_peaks.narrowPeak` | AP2XII-8 peaks at q = 0.075 |
| `data/de/pooled20/AP2XII-8_RH.KD.2h.filtered10.annotations.nodupsPureCCA.de_pooled_time.csv.gz` | Pooled DE table of AP2XII-8 |
| `data/common/genes.tsv.gz` | Gene IDs and names |
| `outputs/11_pareto_front/fig3c_pareto_points.csv` | Front flags from stage 11. Run stage 11 first |

Only `verify.py` reads the references in `data/reference/seminar/`. These are the stored caches of the original run, with the same file names as the outputs.

## Method

The representative setting is q = 0.075, L = 0.25, P = 0.05, c = 95.

1. SM6 tables:
   - For each threshold level of each axis, with the other thresholds at the representative values, count the edges, genes and factors of the stored network.
   - Count the AP2XII-8 edges in each window of the representative network, and the edges of each factor in each window.
   - Apply the edge rule to AP2XII-8 by hand: DE gate (p_adj <= 0.05, |logFC| >= L, detection >= P, |t| >= 2), peak gate (robust z of the fold enrichment above the c trim), weight = -logFC x normalized signal. The script stops if the result is not the stored AP2XII-8 network.
   - For MYB3, mark the genes that the c = 95 trim removes and count the edges that each gene loses (c = 95 against c = 100).
2. Grid table: join the two score tables for the REA arm, seed 0 and the `native` commitment. Read the thresholds from the run ID and check them against the recorded run parameters. Add the front flag from stage 11.
3. One-step stability: compute the adjusted mutual information (AMI) between the REA partition of the representative network and that of each grid neighbour, on the genes that both commit to a cluster. The minimum over the q, L and P neighbours must be the stored `nb_stability`.
4. Consensus: count, for each edge, the front members that contain it (support), and average its weight over these members. The script stops if the support or the weights differ from the stored consensus networks at 33 %, 50 % and 67 %. Then write the support histogram and curve, the member table, the edges of each factor in each window, a sample of 20,000 edge weights (random seed 0), a summary and the AP2XII-8 2-3 h detail.

## Outputs

The stage writes to `outputs/18a_seminar_grn_caches/`.

| File | Read by | Contents |
|---|---|---|
| `grn_oat_sweep.csv` | SM6 | Network size at each one-at-a-time threshold level |
| `grn_rep_tf_per_window.csv` | SM6 | AP2XII-8 positive and negative edges in each window |
| `grn_rep_factor_window.csv` | SM6 | Edges of each factor in each window |
| `grn_tf_de_gated.csv.gz` | SM6 | AP2XII-8 gates and the edge rule applied by hand |
| `grn_tf_cnr_q0.075.csv.gz` | SM6 | AP2XII-8 peak-gene table |
| `grn_tf_peaks_q0.075.csv.gz` | SM6 | AP2XII-8 peaks |
| `grn_trim_MYB3_q0.075.csv` | SM6 | MYB3 peak-gene table with the trim |
| `grn_s3_grid5.csv` | SM7 | The 630 grid networks |
| `grn_s4_nb_rep.csv` | SM7 | AMI against each neighbour |
| `grn_s6_*` (7 files) | SM7 | Consensus support, weights and summary |

## Run

```bash
uv run python stages/11_pareto_front/run.py
uv run python stages/18a_seminar_grn_caches/run.py
uv run python stages/18a_seminar_grn_caches/verify.py
```

The stage takes about 1 minute and uses about 2.4 GB of memory.

## Verification

`verify.py` compares each output with its reference. Strings, booleans and integers must be identical. Floats must agree to a relative difference of 1e-9. The script also lists the files whose content is identical to the reference.

At present, 10 files are identical. In 5 files (`grn_tf_de_gated.csv.gz`, `grn_tf_cnr_q0.075.csv.gz`, `grn_trim_MYB3_q0.075.csv`, `grn_s6_summary.json`, `grn_s6_weight_sample.csv.gz`) and in `grn_s6_tf_window.npz`, some floats differ in the last digits (relative difference 9e-13 or less). The cause is pandas 3.1: it reads the numbers of a CSV file exactly. pandas 3.0, which made the references, rounded some of them. With pandas 3.0, the same code gives files identical to the references.

## Limits

- The GO recall caches `grn_s4_recall_*` of SM7 are not in this stage. Their code needs a large part of the network pipeline and the GO annotation inputs. They come with the GO stage.
- The original scripts also wrote tables that no panel reads. This stage does not make them.
- The original checked each grid run against its `params.json` and the headers of all 630 network files. This stage checks the thresholds against the run parameters in the score table, and the gene count against `grid_n_genes`. This keeps 1.3 GB of network files out of the bundle.
