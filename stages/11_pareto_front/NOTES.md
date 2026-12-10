# Notes on stage 11 (for maintainers)

- The stage selects the clustering arm `ml_rea_dtc_eunone_lkaverage_cons`, seed 0 and the commitment `native`. Each score table then has one row for each of the 630 runs.
- `front_rea.txt` has no newline at the end. The stage writes it the same way.
- `verify.py` also reports which files are identical byte for byte to their references. At the last check, `front_rea.txt`, `rea_pareto_front.xlsx` and `fig3c_pareto_points.csv` were identical.
- When the stage was built, its TSV output `rea_pareto_front.tsv` was checked identical to the TSV of the published table set. The bundle has no reference TSV for it (`data/reference/` has no `rea_pareto_front.tsv`), so `verify.py` compares the TSV with the `Data` sheet only.
- A difference in the `Info` sheet is a failure, as in stages 17a, 17b and 17c.
- The fronts `front_r`, `front_re`, `front_inter` and `front_union` will be inputs of later stages. `data/fronts/` holds only `front_rea.txt` now. No script for them is known.
- The stage uses about 110 MB of memory.
