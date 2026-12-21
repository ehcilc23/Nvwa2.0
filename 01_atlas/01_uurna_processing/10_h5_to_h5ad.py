#!/usr/bin/env python3
"""Convert a Seurat-exported CSC HDF5 count matrix and cell metadata CSV into
a cells x genes AnnData (.h5ad) file with sanitized cell_type_run labels.
"""
from __future__ import annotations

import argparse
import os
import tempfile
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Convert a CSC HDF5 count matrix (genes x cells) and cell metadata CSV "
            "exported by 09_export_rds_to_h5.R into a cells x genes AnnData (.h5ad) file."
        )
    )
    parser.add_argument(
        "--h5-in",
        type=Path,
        required=True,
        help="Input CSC HDF5 file exported by 09_export_rds_to_h5.R (e.g. _counts_csc.h5).",
    )
    parser.add_argument(
        "--meta-in",
        type=Path,
        required=True,
        help="Input cell metadata CSV exported by 09_export_rds_to_h5.R (e.g. cell_metadata.csv).",
    )
    parser.add_argument(
        "--h5ad-out",
        type=Path,
        required=True,
        help="Output AnnData .h5ad file path.",
    )
    parser.add_argument(
        "--celltype-col",
        default="cell_type",
        help="Metadata column used to construct sanitized 'cell_type_run' (default: cell_type).",
    )
    parser.add_argument(
        "--source-rds",
        default=None,
        help="Optional source RDS identifier recorded in adata.uns['source_rds'].",
    )
    parser.add_argument(
        "--keep-h5",
        action="store_true",
        help="Keep the intermediate CSC HDF5 file after writing the .h5ad file (default: remove).",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    tmp_root = Path(tempfile.gettempdir())
    os.environ.setdefault("NUMBA_CACHE_DIR", str(tmp_root / "numba_cache_uurna"))
    os.environ.setdefault("MPLBACKEND", "Agg")
    os.environ.setdefault("MPLCONFIGDIR", str(tmp_root / "matplotlib_uurna"))

    import anndata as ad
    import h5py
    import numpy as np
    import pandas as pd
    from scipy.sparse import csc_matrix

    def decode(values) -> np.ndarray:
        arr = np.asarray(values)
        if arr.dtype.kind not in {"S", "O"}:
            return arr.astype(str)
        return np.asarray(
            [item.decode("utf-8") if isinstance(item, bytes) else str(item) for item in arr],
            dtype=object,
        )

    h5_path: Path = args.h5_in
    meta_path: Path = args.meta_in
    h5ad_path: Path = args.h5ad_out

    if not h5_path.exists():
        raise FileNotFoundError(f"Input HDF5 file not found: {h5_path}")
    if not meta_path.exists():
        raise FileNotFoundError(f"Input metadata CSV not found: {meta_path}")

    print(f"Reading {h5_path}", flush=True)
    with h5py.File(h5_path, "r") as handle:
        n_genes, n_cells = [int(v) for v in handle["shape"][:]]
        indices = np.asarray(handle["i"][:], dtype=np.int32)
        indptr = np.asarray(handle["p"][:], dtype=np.int64)
        data = np.asarray(handle["x"][:], dtype=np.float32)
        genes = decode(handle["genes"][:])
        cells = decode(handle["cells"][:])

    x = csc_matrix((data, indices, indptr), shape=(n_genes, n_cells)).T.tocsr()

    obs = pd.read_csv(meta_path, low_memory=False)
    obs.index = obs["cell_barcode"].astype(str) if "cell_barcode" in obs.columns else cells.astype(str)
    obs = obs.reindex(pd.Index(cells.astype(str)))

    if args.celltype_col not in obs.columns:
        raise KeyError(
            f"Metadata column '{args.celltype_col}' not found in {meta_path}. "
            f"Available columns: {', '.join(map(str, obs.columns))}"
        )

    obs[args.celltype_col] = obs[args.celltype_col].astype(str)
    obs["cell_type_run"] = (
        obs[args.celltype_col]
        .str.replace("+", "plus", regex=False)
        .str.replace(";", "_", regex=False)
        .str.replace(",", "_", regex=False)
    )

    var = pd.DataFrame(
        {"features": genes.astype(str)},
        index=pd.Index(genes.astype(str), name="gene"),
    )

    adata = ad.AnnData(X=x, obs=obs, var=var)
    if args.source_rds:
        adata.uns["source_rds"] = str(args.source_rds)

    h5ad_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"Writing {h5ad_path} ({adata.n_obs} cells x {adata.n_vars} genes)", flush=True)
    adata.write_h5ad(h5ad_path)

    if not args.keep_h5:
        h5_path.unlink(missing_ok=True)

    print("Done", flush=True)


if __name__ == "__main__":
    main()
