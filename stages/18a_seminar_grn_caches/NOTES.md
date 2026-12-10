# Notes on stage 18a (for maintainers)

## Names

The folder name `18a_seminar_grn_caches` and the prefix `grn_` come from an earlier use of these files. They are the source data of the panels of the Supplementary Methods sections on network construction (`grn_oat_sweep.csv`, `grn_rep_*`, `grn_tf_*`, `grn_trim_*`) and on the parameter sweep, Pareto front and consensus network (`grn_s3_*`, `grn_s4_*`, `grn_s6_*`). In the code and in `data/reference/seminar/`, the sections are called SM6 and SM7. Do not rename the folders or the files.

## Verification

- `verify.py` compares each output with `data/reference/seminar/<same name>`. Text, booleans and integers must be identical. Floats must agree to a relative difference of 1e-9. It also lists the files with identical content.
- At the last check, 10 files were identical. In 5 files (`grn_tf_de_gated.csv.gz`, `grn_tf_cnr_q0.075.csv.gz`, `grn_trim_MYB3_q0.075.csv`, `grn_s6_summary.json`, `grn_s6_weight_sample.csv.gz`) and in `grn_s6_tf_window.npz`, some floats differ in the last digits (relative difference 9e-13 or less). The cause is pandas 3.1: it reads the numbers of a CSV file exactly. pandas 3.0, which made the references, rounded some of them. With pandas 3.0, the same code gives files identical to the references.
- Run time about 1 minute, peak memory about 2.4 GB.

## Limits

- The GO recall caches `grn_s4_recall_*` are not in this stage. Their code needs a large part of the network pipeline and the GO annotation inputs. They come with the GO stage.
- The original scripts also wrote tables that no panel reads. This stage does not make them.
- The original checked each grid run against its `params.json` and the headers of all 630 network files. This stage checks the thresholds against the run parameters in the score table, and the gene count against `grid_n_genes`. This keeps 1.3 GB of network files out of the bundle.
