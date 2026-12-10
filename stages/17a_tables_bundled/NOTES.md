# Notes on stage 17a (for maintainers)

## Inputs and references

- `run.py` reads the run records of stage 05 from `data/de/pooled20_runs/` (core part). When `outputs/05_pooled_de/` has run records of a new run of stage 05, `verify.py` checks that each agrees with its bundled copy in the fields that `run.py` uses (seeds, partitions, variant, cell numbers, row numbers).
- The text of the `Info` sheets was edited by hand. It exists only in the published workbooks. `extract_info.py` copied it to `text/<key>.info.json`, and `run.py` writes it back without changes. `run.py` stops if the sheets, row numbers or column names in this text do not agree with the data.
- `verify.py` reads the published workbooks `data/reference/<key>.xlsx`. For `pooled_de_files`, the reference is the revision of 2026-12-05 with the SRA columns.
- When the stage was built, its six TSV outputs were checked identical to the TSVs of the published table set. The bundle has no reference TSVs for this stage (`data/reference/` has none), so `verify.py` compares each TSV with its sheet of the published workbook only, cell by cell.

## Verification

- `verify.py` reports which workbooks are identical byte for byte to the published workbooks. At the last check, all five were identical.
- `run.py` takes about 30 seconds and 360 MB. `verify.py` takes about 45 seconds and 200 MB.

## Differences from the original procedure

- The original run of `binding_response` wrote its values to a CSV file with six significant digits, then read them back and rounded them. The stage does the same two steps, so it gets the same values in all cells. See the function `_sig6` in `run.py`.
- The original run of `binding_response` removed the genes on the unplaced KE scaffolds. It found these genes in the deepTools matrices of the CUT&RUN samples. The stage keeps the genes of the promoter window file instead. The original run checked that each gene of a set is either on a KE scaffold or in this file. Thus, the two methods give the same sets, and the matrices are not in the bundle.
- The original run of `binding_response` also checked the CUT&RUN target table against the promoter intersection table of each sample. The stage does not repeat this check.
- The cell counts come from the run records of stage 05, not from the `pooled.meta.json` files of the original run. The values are the same.

## Code origin

The code comes from the figure code of the paper (tgrn-figures), which has no version control:

- Windows, phases and the counts of `de_summary`: `supp/scripts/de_timecourse_core.py` and `supp/scripts/build_de_timecourse_calls_all.py`.
- Direct and indirect targets of `de_summary`: `fig1/scripts/fig1_data.py`.
- `binding_response`: `fig3/scripts/build_cnr_de_overlap.py` (the function `compute`, with the default options).

No script was kept for the assembly of the workbooks. The assembly here reproduces the published workbooks.
