#!/usr/bin/env python3
"""Export an exact-size, proportionally stratified control ST subset.

Selected spots preserve the original Sample x Organ proportions via
largest-remainder allocation. This subset is intended for out-of-sample
reference UMAP projection rather than all-spot abundance estimation.
"""

from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np
    import scipy.sparse as sp


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Export a proportionally stratified spatial transcriptomics (ST) "
            "subset from an AnnData .h5ad file into MatrixMarket format."
        )
    )
    parser.add_argument(
        "--h5ad",
        required=True,
        help="Path to whole-body ST AnnData .h5ad file (e.g., GSE248904_All_Samples.h5ad).",
    )
    parser.add_argument(
        "--outdir",
        required=True,
        help="Output directory for MatrixMarket files and selection manifest.",
    )
    parser.add_argument(
        "--samples",
        default="CTRL_1,CTRL_2",
        help="Comma-separated sample IDs to include [default: %(default)s].",
    )
    parser.add_argument(
        "--group-cols",
        default="Sample,Organ",
        help="Comma-separated obs columns defining stratification groups [default: %(default)s].",
    )
    parser.add_argument(
        "--target-spots",
        type=int,
        default=500_000,
        help="Exact total number of ST spots to sample [default: %(default)s].",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=20260831,
        help="Random seed for deterministic sampling [default: %(default)s].",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite existing exported files in --outdir.",
    )
    return parser.parse_args()


def largest_remainder_allocation(sizes: np.ndarray, target: int) -> np.ndarray:
    """Allocate exactly target observations in proportion to stratum sizes."""
    import numpy as np

    total = int(sizes.sum())
    if target < 1 or target > total:
        raise ValueError(f"target-spots must be in [1, {total}], got {target}")
    quotas = sizes.astype(float) * (target / total)
    allocated = np.floor(quotas).astype(int)
    remainder = target - int(allocated.sum())
    if remainder:
        # Stable mergesort breaks ties deterministically in sorted group order.
        order = np.argsort(-(quotas - allocated), kind="mergesort")
        allocated[order[:remainder]] += 1
    if int(allocated.sum()) != target or np.any(allocated > sizes):
        raise RuntimeError("Invalid proportional allocation")
    return allocated


def write_mtx_gz(matrix: sp.spmatrix, path: Path) -> None:
    import scipy.io as sio

    with gzip.open(path, "wb") as handle:
        sio.mmwrite(handle, matrix, field="integer")


def main() -> None:
    # Parse CLI arguments before importing heavy scientific packages so --help
    # works cleanly without non-stdlib dependencies installed.
    args = parse_args()

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    outputs = [
        outdir / "matrix.mtx.gz",
        outdir / "features.tsv.gz",
        outdir / "barcodes.tsv.gz",
        outdir / "obs.csv.gz",
        outdir / "sampling_by_group.csv",
        outdir / "selection_manifest.json",
    ]
    if any(path.exists() for path in outputs) and not args.force:
        raise FileExistsError(
            "Output exists; use a new --outdir or pass --force after inspection"
        )

    group_cols = [value.strip() for value in args.group_cols.split(",") if value.strip()]
    samples = [value.strip() for value in args.samples.split(",") if value.strip()]
    if not samples or not group_cols:
        raise ValueError("--samples and --group-cols must not be empty")

    h5ad_path = Path(args.h5ad).resolve()
    if not h5ad_path.is_file():
        raise FileNotFoundError(f"Input h5ad file not found: {h5ad_path}")

    print(f"[load backed] {h5ad_path}", flush=True)
    adata = ad.read_h5ad(h5ad_path, backed="r")
    obs = adata.obs.copy()
    required = {"Sample", "Sample_Barcode", *group_cols}
    missing = sorted(required.difference(obs.columns))
    if missing:
        raise KeyError(f"h5ad obs lacks columns: {missing}")

    available = set(obs["Sample"].astype(str))
    unknown = sorted(set(samples).difference(available))
    if unknown:
        raise ValueError(f"Unknown samples: {unknown}")
    eligible = obs["Sample"].astype(str).isin(samples).to_numpy()
    eligible_idx = np.flatnonzero(eligible)
    if not eligible_idx.size:
        raise ValueError("No eligible spots found for the specified --samples")

    frame = obs.iloc[eligible_idx].loc[:, group_cols].astype(str).copy()
    frame["_position"] = eligible_idx
    grouped = list(frame.groupby(group_cols, sort=True, observed=True))
    sizes = np.asarray([len(group) for _, group in grouped], dtype=int)
    allocation = largest_remainder_allocation(sizes, args.target_spots)

    rng = np.random.default_rng(args.seed)
    selected = []
    audit_rows = []
    for (keys, group), n_selected in zip(grouped, allocation):
        positions = group["_position"].to_numpy(dtype=np.int64)
        chosen = rng.choice(positions, size=int(n_selected), replace=False)
        selected.append(chosen)
        keys = keys if isinstance(keys, tuple) else (keys,)
        row = {name: value for name, value in zip(group_cols, keys)}
        row.update(n_available=int(len(positions)), n_selected=int(n_selected))
        audit_rows.append(row)

    selected_idx = np.sort(np.concatenate(selected))
    if selected_idx.size != args.target_spots:
        raise RuntimeError("Selected spot count differs from --target-spots")
    selected_obs = obs.iloc[selected_idx].copy()
    barcodes = selected_obs["Sample_Barcode"].astype(str)
    if not barcodes.is_unique:
        raise ValueError("Sample_Barcode is not unique in the selected spots")

    print(
        f"[subset] {selected_idx.size:,} / {eligible_idx.size:,} eligible control spots",
        flush=True,
    )
    subset = adata[selected_idx, :].to_memory()
    matrix = subset.X
    if not sp.issparse(matrix):
        matrix = sp.csr_matrix(matrix)
    matrix = matrix.tocsr()
    if matrix.nnz and not np.allclose(matrix.data, np.rint(matrix.data)):
        raise ValueError(
            "adata.X is not raw integer-like counts; refusing MatrixMarket export"
        )
    write_mtx_gz(matrix.T.tocoo().astype(np.int32), outdir / "matrix.mtx.gz")

    gene_ids = (
        subset.var["gene_ids"].astype(str).to_numpy()
        if "gene_ids" in subset.var.columns
        else subset.var_names.astype(str).to_numpy()
    )
    pd.DataFrame(
        {
            "gene_id": gene_ids,
            "gene_symbol": subset.var_names.astype(str),
            "feature_type": "Gene Expression",
        }
    ).to_csv(
        outdir / "features.tsv.gz",
        sep="\t",
        header=False,
        index=False,
        compression="gzip",
    )
    pd.Series(barcodes.to_numpy()).to_csv(
        outdir / "barcodes.tsv.gz",
        sep="\t",
        header=False,
        index=False,
        compression="gzip",
    )
    selected_obs.insert(0, "barcode", barcodes.to_numpy())
    selected_obs.to_csv(outdir / "obs.csv.gz", index=False, compression="gzip")
    pd.DataFrame(audit_rows).to_csv(outdir / "sampling_by_group.csv", index=False)

    sample_counts = (
        selected_obs["Sample"].astype(str).value_counts().sort_index().to_dict()
    )
    manifest = {
        "source_h5ad": str(h5ad_path),
        "source_shape": [int(adata.n_obs), int(adata.n_vars)],
        "samples": samples,
        "eligible_control_spots": int(eligible_idx.size),
        "target_spots": int(args.target_spots),
        "selected_spots": int(selected_idx.size),
        "selected_by_sample": {key: int(value) for key, value in sample_counts.items()},
        "group_cols": group_cols,
        "allocation": "proportional_largest_remainder_exact_target",
        "seed": int(args.seed),
        "note": (
            "Sampling preserves Sample x Organ proportions; "
            "it is not an all-spot abundance analysis."
        ),
    }
    with open(outdir / "selection_manifest.json", "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
    print(f"[done] {outdir}", flush=True)


if __name__ == "__main__":
    main()
