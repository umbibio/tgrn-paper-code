# Pareto front of the 630 networks

Stage folder: `stages/11_pareto_front/`

This stage finds the Pareto front of the 630 networks of the parameter grid. It makes one supplementary table, the list of the 61 front networks and the source data of Fig 3C.

| Key | Title | Contents | Sheets |
|---|---|---|---|
| `rea_pareto_front` | Parameter grid and Pareto front | Each of the 630 networks with its four thresholds, its three objectives, its size and a Pareto-front flag | `Info`, `Data` (630 rows) |

## Run

```bash
uv run python stages/11_pareto_front/run.py
uv run python stages/11_pareto_front/verify.py
```

- Time: about 1 second. Memory: about 110 MB.
- Needs: the core part of the data. No other stage. No R.
- Stages 17f, 18a, 18c and 18d read the results of this stage.

## Expected

`verify.py` prints `PASS`. It compares each output with the published value:

- The front list has the same run IDs in the same order.
- The `Data` sheet and the TSV file match the published workbook value by value. Numbers agree to a relative difference of 1e-12. Text is identical.
- The `Info` sheet matches the published `Info` sheet value by value. A difference there is a failure.
- The Fig 3C data match the published data in the same way.

## Outputs

The stage writes to `outputs/11_pareto_front/`.

| File | Paper item | Contents |
|---|---|---|
| `rea_pareto_front.xlsx` | Table `rea_pareto_front` | Sheets `Info` and `Data` (630 rows, 14 columns) |
| `rea_pareto_front.tsv` | Table `rea_pareto_front` | The `Data` sheet as TSV. The text of the `Info` sheet is in `#` lines |
| `fig3c_pareto_points.csv` | Fig 3C, source data | Run ID, the four thresholds, the three objectives and the front flag of the 630 networks |
| `front_rea.txt` | Front list for the consensus network | The 61 front networks, one run ID per line |

## Inputs

| Path in `data/` | Contents |
|---|---|
| `grid5/scores_grid.tsv` | Reach and one-step stability of each network |
| `grid5/scores.tsv` | GO recall, network size and run parameters of each network |

Only `verify.py` reads these published files: `fronts/front_rea.txt`, `reference/rea_pareto_front.xlsx` and `reference/fig3_scores.csv`.

## Method

See the Methods, "Parameter sweep".

1. Select the 630 networks that the REA gene clustering scores (seed 0). REA is the gene clustering of the paper, which fuses the regulatory, expression and accessibility layers (see the [data guide](../../docs/DATA.md#file-names)). Each network has one row.
2. Join the two score tables on the run ID. Read the thresholds q, L, P and c from the run ID. Check them against the recorded run parameters. The [data guide](../../docs/DATA.md#network-thresholds) explains the thresholds.
3. Use three objectives: reach, one-step stability and GO recall. All three are maximized.
4. Network *i* dominates network *j* when *i* is at least equal to *j* on each objective and higher on one or more. The comparisons are exact, with no tolerance. For each network, count the networks that dominate it. The front is the set of networks with a count of 0.
5. Mark the representative setting (q = 0.075, L = 0.25, P = 0.05, c = 95). It is a front member.

## Notes for readers

- The front comes from the objectives at full precision. The table gives them to six decimals. Exact dominance also holds at this precision.
- This stage rebuilds only the front of the REA clustering.
