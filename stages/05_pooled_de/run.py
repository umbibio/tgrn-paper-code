"""Stage 05: pooled differential expression (DE) of each knockdown against RH.

For each of the 21 knockdowns (factors), runs the 20 seeds of the pseudobulk limma-voom analysis
(nodupsPureCCA annotations) and pools them with Rubin's rules (m = 20, intersection variant). Then
attaches the expression statistics of the two arms and writes the two delivered tables:

  <stem>.de_pooled_time.csv.gz   the 24 time-window contrasts
  <stem>.de_pooled_bulk.csv.gz   the bulk contrast
  <stem>.run.json                cell counts, fit diagnostics of each seed, pooling audits, run time

<stem> is "<sample>.filtered10.annotations.nodupsPureCCA". The tables have the columns, the row
order and the "#" preamble of the delivered tables. Only the code line of the preamble is new.

Reads data/scrna/ and the input manifests data/INPUTS_MANIFEST.<part>.tsv. Writes outputs/05_pooled_de/.
The counts come from the combined object data/scrna/tgrn_scrna.h5ad (optional scrna bundle). The stage
takes the cells and genes of each library from it, which gives the counts layer of the filtered object
of the library. The "inputs" line of the preamble names the filtered objects and their sha256, from the
provenance of the combined object.
Needs R with limma and edgeR. Set RSCRIPT to choose the Rscript executable.

Run: uv run python stages/05_pooled_de/run.py [--factor NAME ...] [--quick] [--skip-existing]
--factor selects factors by sample name or prefix (for example AP2X-7). --quick runs only the
factor of the quick test (QUICK_FACTOR). The default is all 21 factors.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import resource
import time
from pathlib import Path

import pandas as pd

from tgrn_paper import scrna
from tgrn_paper.de import run_pooled_de as R
from tgrn_paper.de.aggregate import aggregate, expression_stats
from tgrn_paper.de.pseudobulk_fit import fit_and_contrast
from tgrn_paper.de.rubin_pool_de import pool_all

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = ROOT / "outputs" / "05_pooled_de"
VERSION = "nodupsPureCCA"
N_SEEDS = 20
SAMPLES = [
    "AAF1_RH.KD.2h", "AP2III-2_RH.KD.2h.260110", "AP2IX-5_RH.KD.2h", "AP2IX-7_RH.KD.2h",
    "AP2VIII-7_RH.KD.2h.260110", "AP2VIIa-6_RH.KD.2h.260110", "AP2X-7_RH.KD.2h.260110",
    "AP2XI-4_RH.KD.2h.260110", "AP2XI-5_RH.KD.2h", "AP2XII-2_RH.KD.2h", "AP2XII-8_RH.KD.2h",
    "AP2XII-9_RH.KD.2h.250630", "ASF1_RH.KD.2h", "HDAC3_RH.KD.2h", "HDAC5_RH.KD.2h", "HP1_RH.KD.2h",
    "MORC_RH.KD.2h", "MYB3_RH.KD.2h", "MYBX_RH.KD.2h.260110", "MYBY_RH.KD.2h.260110", "SNIP1_RH.KD.2h",
]
#: The factor of the quick test: one of the bulk cells with an infinite eBayes prior df.
QUICK_FACTOR = "AP2X-7_RH.KD.2h.260110"
KINDS = ("time", "bulk")
CARRIED_COLUMNS = ["pct_expr_cnd", "pct_expr_ref", "num_expr_cnd", "num_expr_ref",
                   "tot_expr_cnd", "tot_expr_ref", "mean_cnd", "mean_ref"]
GUARD = ("p / p_adj are a RANKING / STABILITY SCORE, not a calibrated condition-level p-value: "
         "if there is one biological sample per condition, the pseudo-replicates are partitions of "
         "that sample's cells, not independent biological units.")
CODE_LINE = "code=https://github.com/umbibio/tgrn-paper-code  (stages/05_pooled_de, src/tgrn_paper/de)"


SCRNA_H5AD = DATA / "scrna" / "tgrn_scrna.h5ad"


def h5ad_name(sample: str) -> str:
    """The file name of the filtered object of a library (the source of its counts in the combined object)."""
    return f"{sample}.filtered10.h5ad"


def annotations(sample: str) -> Path:
    return DATA / "scrna/annotations" / f"{R.stem(sample, VERSION)}.csv.gz"


def table_name(sample: str, kind: str) -> str:
    return f"{R.stem(sample, VERSION)}.de_pooled_{kind}.csv.gz"


def select(names: list[str] | None, quick: bool) -> list[str]:
    if quick:
        return [QUICK_FACTOR]
    if not names:
        return list(SAMPLES)
    out = []
    for n in names:
        hits = [s for s in SAMPLES if s == n or s.split("_RH")[0] == n]
        if len(hits) != 1:
            raise SystemExit(f"unknown factor {n!r}. Use a sample name or its factor, for example AP2X-7")
        out += hits
    return out


def manifest_sha() -> dict[str, str]:
    """The sha256 of each input by file name, from the manifests of all parts, and of each filtered object,
    from the provenance of the combined object."""
    out: dict[str, str] = {}
    for manifest in sorted(DATA.glob("INPUTS_MANIFEST.*.tsv")):
        with open(manifest, newline="") as f:
            out |= {Path(r["path"]).name: r["sha256"] for r in csv.DictReader(f, delimiter="\t")}
    return out | scrna.source_sha256(SCRNA_H5AD)


def need_scrna(samples: list[str]) -> None:
    """Stop with a clear message when the combined object (scrna bundle) is not in data/."""
    if not SCRNA_H5AD.is_file():
        raise SystemExit(f"stage 05 needs the scrna bundle: {SCRNA_H5AD.relative_to(ROOT)} is not in data/. "
                         "Deploy it: python3 scripts/inputs.py deploy scrna")
    missing = [s for s in [R.REFERENCE_SAMPLE, *samples] if s not in scrna.libraries(SCRNA_H5AD)]
    if missing:
        raise SystemExit(f"{SCRNA_H5AD.name} has no library {missing[0]}")


def carried(stats: pd.DataFrame, cell: str) -> pd.DataFrame:
    """The expression statistics of the two arms of one contrast cell, one row per gene."""
    ident = cell.split("|")[0].split(":", 1)[1] if "|" in cell else ""
    cnd, ref = (f"{g}_{ident}" if ident else g for g in (R.CONDITION_GROUP, R.REFERENCE_GROUP))
    out = pd.DataFrame(index=stats.index)
    for stat in ("pct_expr", "num_expr", "tot_expr"):
        out[f"{stat}_cnd"] = stats[f"{stat}_{cnd}"]
        out[f"{stat}_ref"] = stats[f"{stat}_{ref}"]
    out["mean_cnd"] = out["tot_expr_cnd"] / out["num_expr_cnd"]
    out["mean_ref"] = out["tot_expr_ref"] / out["num_expr_ref"]
    return out[CARRIED_COLUMNS]


def write_table(df: pd.DataFrame, path: Path, lines: list[str]) -> None:
    """CSV with a "#" preamble, gzip-compressed. Read it with pd.read_csv(path, comment="#")."""
    text = "".join(f"# {ln}\n" for ln in [*lines, "INTERPRETATION GUARD: " + GUARD])
    text += df.to_csv(index=False)
    tmp = path.with_name(path.name + ".part")
    with gzip.open(tmp, "wt", newline="") as f:
        f.write(text)
    tmp.replace(path)


def run_sample(sample: str, reference, sha: dict[str, str]) -> dict:
    t0 = time.time()
    kd = R.load_dataset(SCRNA_H5AD, sample, annotations(sample))
    combined = R.build_combined(reference, kd)
    keys = R.identity_keys(combined)

    stats = {key: expression_stats(combined, R.GROUP_KEY, key) for key in keys}
    longs, fit_diag = [], {}
    for seed in range(N_SEEDS):
        ts = time.time()
        for key in keys:
            R.seed_all(seed)
            pb = aggregate(combined, R.GROUP_KEY, key, R.REPLICAS_PER_GROUP, R.MIN_CELLS_PER_GROUP)
            tables, diag = fit_and_contrast(pb, R.GROUP_KEY, R.CONDITION_GROUP, R.REFERENCE_GROUP, key)
            fit_diag.setdefault(key or R.BULK_KEY, {})[str(seed)] = diag
            for cell, tt in tables.items():
                longs.append(tt.reset_index().assign(contrast=cell, seed=seed).loc[:, R.LONG_COLUMNS])
        print(f"  [{sample}] seed {seed}: {time.time() - ts:.1f}s", flush=True)
    long = pd.concat(longs, ignore_index=True)
    del longs

    pooled, audits = pool_all(long, m_min=N_SEEDS, m_expected=N_SEEDS)
    pooled = pooled.rename(columns=R.VARIANCE_COLUMN_RENAME)
    for a in audits.values():
        if a["n_W_zero"]:
            raise RuntimeError(f"{sample}: n_W_zero > 0, the p_adj of a cell is NaN")
    flat = pd.concat([carried(stats[c.split(":")[0] if "|" in c else None], c)
                      .rename_axis("gene_ids").reset_index().assign(contrast=c)
                      for c in pooled["contrast"].unique()], ignore_index=True)
    pooled = pooled.merge(flat, on=["contrast", "gene_ids"], how="left", validate="1:1")
    if pooled[["pct_expr_cnd", "pct_expr_ref"]].isna().any(axis=None):
        raise RuntimeError(f"{sample}: a pooled gene has no expression statistics")
    pooled.insert(0, "sample", sample)
    pooled.insert(1, "interval", pooled["contrast"].where(pooled["contrast"] != R.BULK_CONTRAST, R.BULK_KEY))

    inputs = [("counts", h5ad_name(R.REFERENCE_SAMPLE)), ("annotations", annotations(R.REFERENCE_SAMPLE).name),
              ("counts", h5ad_name(sample)), ("annotations", annotations(sample).name)]
    seeds = ",".join(map(str, range(N_SEEDS)))
    is_bulk = pooled["interval"] == R.BULK_KEY
    for kind, part in (("time", pooled[~is_bulk]), ("bulk", pooled[is_bulk])):
        write_table(part.sort_values(["interval", "gene_ids"]).reset_index(drop=True),
                    OUT / table_name(sample, kind), [
                        f"sample={sample}  de_version={VERSION}  kind={kind}",
                        f"pooling=rubin  m={N_SEEDS}  m_min={N_SEEDS}  variant=intersection",
                        f"seeds={seeds}",
                        CODE_LINE,
                        "inputs: " + "  ".join(f"{role}={name}:{sha[name][:12]}" for role, name in inputs),
                        f"replicas_per_group={R.REPLICAS_PER_GROUP} min_cells_per_group={R.MIN_CELLS_PER_GROUP}",
                        "columns: effect=Qbar stat=t_pooled raw_p=p adjusted=p_adj",
                        "variance: V_within V_between V_total V_between_frac V_riv",
                        "BH family = genes within one contrast cell; cells not re-adjusted.",
                    ])
    record = {
        "sample": sample, "de_version": VERSION, "m": N_SEEDS,
        "n_cells_wt": int(reference.n_obs), "n_cells_kd": int(kd.n_obs),
        "rows_time": int((~is_bulk).sum()), "rows_bulk": int(is_bulk.sum()),
        "per_seed_fit": fit_diag,
        "audits": {c: {k: int(v) for k, v in a.items()} for c, a in audits.items()},
        "elapsed_s": round(time.time() - t0, 1),
    }
    (OUT / f"{R.stem(sample, VERSION)}.run.json").write_text(json.dumps(record, indent=1))
    return record


def peak_mb() -> float:
    """Peak resident memory of this process in MB. Each Rscript call adds about 0.6 GB while it runs."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--factor", action="append", help="sample name or factor, repeatable (default: all 21)")
    ap.add_argument("--quick", action="store_true", help=f"run only {QUICK_FACTOR}")
    ap.add_argument("--skip-existing", action="store_true", help="skip factors whose outputs are complete")
    args = ap.parse_args()
    samples = select(args.factor, args.quick)
    OUT.mkdir(parents=True, exist_ok=True)
    if args.skip_existing:
        done = [s for s in samples if (OUT / f"{R.stem(s, VERSION)}.run.json").is_file()
                and all((OUT / table_name(s, k)).is_file() for k in KINDS)]
        samples = [s for s in samples if s not in done]
        print(f"skip {len(done)} complete factor(s)", flush=True)
    need_scrna(samples)
    t0 = time.time()
    sha = manifest_sha()
    reference = R.load_dataset(SCRNA_H5AD, R.REFERENCE_SAMPLE, annotations(R.REFERENCE_SAMPLE))
    print(f"reference {R.REFERENCE_SAMPLE}: {reference.n_obs} cells", flush=True)
    for i, sample in enumerate(samples, 1):
        rec = run_sample(sample, reference, sha)
        print(f"[{i}/{len(samples)}] {sample}: {rec['n_cells_kd']} KD cells, {rec['elapsed_s']}s, "
              f"peak RAM {peak_mb():.0f} MB (Python)", flush=True)
    print(f"done: {len(samples)} factor(s) in {time.time() - t0:.0f}s, peak RAM {peak_mb():.0f} MB (Python)",
          flush=True)


if __name__ == "__main__":
    main()
