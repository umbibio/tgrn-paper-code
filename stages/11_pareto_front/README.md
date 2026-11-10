# Stage 11: Pareto front

This stage finds the Pareto front of the 630 networks of the parameter grid. It writes the front member list, the supplementary table `rea_pareto_front` and the data of Fig 3C.

## Inputs

| Path | Contents |
|---|---|
| `data/grid5/scores_grid.tsv` | Grid-level scores of each run: `cl_reach` (reach) and `nb_stability` (one-step stability) |
| `data/grid5/scores.tsv` | Scores of each run: `mlr_rnative_pooled` (GO recall), network size and run parameters |

Only `verify.py` reads the references:

| Path | Contents |
|---|---|
| `data/fronts/front_rea.txt` | The 61 front members of the original run |
| `data/reference/rea_pareto_front.xlsx` | The published workbook `rea_pareto_front` |
| `data/reference/fig3_scores.csv` | The data of the published Fig 3C |

## Method

1. Select the rows of the REA clustering arm (`ml_rea_dtc_eunone_lkaverage_cons`), seed 0 and the `native` commitment. Each table then has one row for each of the 630 runs.
2. Join the two tables on `run_id`. Read the thresholds q, L, P and c from the run ID. Check them against the recorded run parameters.
3. Use three objectives: reach, one-step stability and GO recall. All three are maximized.
4. Network *i* dominates network *j* when *i* is at least equal to *j* on each objective and higher on one or more. The comparisons are exact, with no tolerance. For each network, count the networks that dominate it. The front is the set of networks with a count of 0.
5. Mark the representative setting (q = 0.075, L = 0.25, P = 0.05, c = 95). It is a front member.

The front comes from the full-precision objectives. The table gives the objectives to six decimals. Exact dominance also holds at this precision.

## Outputs

The stage writes to `outputs/11_pareto_front/`.

| File | Contents |
|---|---|
| `front_rea.txt` | The 61 front members, one run ID on each line, in the order of the score table |
| `rea_pareto_front.xlsx` | The supplementary table, with the sheets `Info` and `Data` (630 rows, 14 columns) |
| `rea_pareto_front.tsv` | The `Data` sheet as TSV. The text of the `Info` sheet is in the comment lines that start with `#` |
| `fig3c_pareto_points.csv` | The data of Fig 3C: run ID, thresholds, the three objectives and the front flag of the 630 networks |

The file `front_rea.txt` has no newline at the end, the same as the original file.

## Run

```bash
uv run python stages/11_pareto_front/run.py
uv run python stages/11_pareto_front/verify.py
```

The stage takes about 1 second and uses about 110 MB of memory.

## Verification

`verify.py` compares each output with its reference:

- `front_rea.txt`: the same run IDs in the same order.
- `rea_pareto_front.xlsx` and `rea_pareto_front.tsv`: cell by cell with the `Data` sheet of the reference. Numbers must agree to a relative difference of 1e-12. Strings must be identical. The script compares the `Info` sheet separately.
- `fig3c_pareto_points.csv`: cell by cell, with the same rules.

The script also reports the files that are identical byte for byte. At present, `front_rea.txt`, `rea_pareto_front.xlsx` and `fig3c_pareto_points.csv` are identical to their references. The TSV is identical to the TSV of the published table set.

## Limits

This stage makes only the REA front. The fronts `front_r`, `front_re`, `front_inter` and `front_union` are inputs of later stages. No script for them is known.
