"""Read parts of the combined scRNA-seq object data/scrna/tgrn_scrna.h5ad (scrna part).

The object holds the 249,877 cells of the 22 filtered libraries, one library after the other, with the
raw counts in X (CSR, integers). The genes are the union of the genes of the 22 libraries. The genes of
one library are the columns where varm["in_library"][<library>] is True, in the order of its filtered
object. scripts/build_scrna_h5ad.py makes the object and checks it against the 22 filtered objects.

The functions here read only the rows and columns that they need (with h5py), so they use little memory.
library_counts() gives the counts of one library in the form of the counts layer of its filtered object
(a float32 CSC matrix of the cells by the genes of the library).
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import read_elem

ROOT = Path(__file__).resolve().parents[2]
PATH = ROOT / "data" / "scrna" / "tgrn_scrna.h5ad"


def present(path: Path = PATH) -> bool:
    return Path(path).is_file()


@lru_cache(maxsize=4)
def _layout(path: Path) -> tuple[dict[str, slice], np.ndarray, pd.Index, pd.DataFrame]:
    """The rows of each library, the barcodes, the gene IDs and the gene mask of each library."""
    with h5py.File(path, "r") as f:
        lib = read_elem(f["obs/library"])
        barcodes = np.asarray(read_elem(f["obs/barcode"]), dtype=object)
        genes = pd.Index(read_elem(f["var"][f["var"].attrs["_index"]]))
        in_lib = read_elem(f["varm/in_library"])
    codes = lib.codes
    rows = {}
    for i, name in enumerate(lib.categories):
        idx = np.flatnonzero(codes == i)
        if len(idx) == 0 or idx[-1] - idx[0] + 1 != len(idx):
            raise ValueError(f"{path.name}: the cells of {name} are not one block of rows")
        rows[str(name)] = slice(int(idx[0]), int(idx[-1]) + 1)
    in_lib.index = genes
    return rows, barcodes, genes, in_lib


def libraries(path: Path = PATH) -> list[str]:
    return list(_layout(Path(path))[0])


def library_rows(library: str, path: Path = PATH) -> slice:
    rows = _layout(Path(path))[0]
    if library not in rows:
        raise KeyError(f"{library} is not a library of {Path(path).name}")
    return rows[library]


def library_barcodes(library: str, path: Path = PATH) -> pd.Index:
    return pd.Index(_layout(Path(path))[1][library_rows(library, path)], name="barcode")


def library_genes(library: str, path: Path = PATH) -> pd.Index:
    _, _, genes, in_lib = _layout(Path(path))
    return genes[in_lib[library].to_numpy(bool)]


def library_counts(library: str, path: Path = PATH) -> tuple[sp.csc_matrix, pd.Index, pd.Index]:
    """The counts of one library as in its filtered object: (float32 CSC cells x genes, barcodes, genes).

    The cells and the genes are those of the filtered object of the library, in its order.
    """
    path = Path(path)
    rows = library_rows(library, path)
    _, _, genes, in_lib = _layout(path)
    mask = in_lib[library].to_numpy(bool)
    with h5py.File(path, "r") as f:
        x = f["X"]
        if x.attrs["encoding-type"] != "csr_matrix":
            raise ValueError(f"{path.name}: X is not a CSR matrix")
        indptr = x["indptr"][rows.start:rows.stop + 1].astype(np.int64)
        lo, hi = int(indptr[0]), int(indptr[-1])
        data = x["data"][lo:hi].astype(np.float32)
        indices = x["indices"][lo:hi]
    csr = sp.csr_matrix((data, indices, indptr - lo), shape=(rows.stop - rows.start, len(genes)))
    if csr[:, ~mask].nnz:
        raise ValueError(f"{path.name}: {library} has counts in genes that are not in its gene set")
    csc = csr[:, mask].tocsc()
    csc.sort_indices()
    return csc, library_barcodes(library, path), genes[mask]


def obs_columns(columns: list[str], library: str | None = None, path: Path = PATH) -> pd.DataFrame:
    """obs columns of all cells, or of one library, indexed by the barcode (one library) or the cell name."""
    path = Path(path)
    with h5py.File(path, "r") as f:
        g = f["obs"]
        rows = library_rows(library, path) if library else slice(None)
        if library:
            index = library_barcodes(library, path)
        else:
            index = pd.Index(read_elem(g[g.attrs["_index"]]), name="cell")
        out = {c: read_elem(g[c])[rows] for c in columns}
    return pd.DataFrame(out, index=index)


def obsm(key: str, library: str | None = None, path: Path = PATH) -> np.ndarray:
    """One obsm array, for all cells or for one library."""
    path = Path(path)
    rows = library_rows(library, path) if library else slice(None)
    with h5py.File(path, "r") as f:
        return f["obsm"][key][rows]


def source_sha256(path: Path = PATH) -> dict[str, str]:
    """File name -> sha256 of the sources of the object (uns["provenance"]["sources"])."""
    with h5py.File(Path(path), "r") as f:
        src = read_elem(f["uns/provenance/sources"])
    return {Path(p).name: s for p, s in zip(src["path"], src["sha256"])}
