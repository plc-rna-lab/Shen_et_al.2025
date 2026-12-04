"""Build donor/state/cell-type raw pseudobulk counts from the downloaded H5AD."""

from __future__ import annotations

import argparse
import json
import os
import platform
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy
from scipy import sparse


CELL_TYPES = ["B", "NK", "T4", "T8", "cM", "ncM", "cDC", "pDC"]
STATES = ["na", "managed", "flare", "treated"]
CHUNK_SIZE = 5000


def build(h5ad_path: Path, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    print(f"Opening raw H5AD in backed mode: {h5ad_path}", flush=True)
    adata = ad.read_h5ad(h5ad_path, backed="r")
    try:
        if adata.raw is None:
            raise ValueError("The H5AD has no .raw matrix; raw counts are required.")
        required_obs = [
            "ind_cov", "disease_state", "author_cell_type",
            "self_reported_ethnicity", "sex",
        ]
        missing = [name for name in required_obs if name not in adata.obs.columns]
        if missing:
            raise ValueError(f"Missing H5AD observation fields: {missing}")
        if "feature_name" not in adata.raw.var.columns:
            raise ValueError("adata.raw.var must contain the 'feature_name' gene-symbol field.")

        genes = adata.raw.var["feature_name"].astype(str).to_numpy()
        obs = adata.obs[required_obs].copy()
        for column in required_obs:
            obs[column] = obs[column].astype(str)
        keep = obs["disease_state"].isin(STATES) & obs["author_cell_type"].isin(CELL_TYPES)
        cell_indices = np.flatnonzero(keep.to_numpy())
        obs_keep = obs.iloc[cell_indices].copy()
        obs_keep["group_id"] = (
            obs_keep["ind_cov"] + "__" + obs_keep["disease_state"] + "__"
            + obs_keep["author_cell_type"]
        )

        # Donor ancestry/sex are read directly from H5AD metadata. Assert that
        # repeated cell records for a donor do not disagree on either field.
        donor_rows = obs[["ind_cov", "self_reported_ethnicity", "sex"]].drop_duplicates()
        conflicts = donor_rows.groupby("ind_cov", dropna=False).agg(
            ancestry_values=("self_reported_ethnicity", "nunique"),
            sex_values=("sex", "nunique"),
        )
        bad = conflicts[(conflicts["ancestry_values"] > 1) | (conflicts["sex_values"] > 1)]
        if len(bad):
            raise ValueError(
                "Donor-level ancestry or sex is inconsistent for: "
                + ", ".join(map(str, bad.index[:10]))
            )
        donor_rows = donor_rows.drop_duplicates("ind_cov", keep="first").rename(
            columns={"ind_cov": "donor", "self_reported_ethnicity": "ancestry"}
        )
        donor_rows.to_csv(output_dir / "donor_metadata.csv", index=False)

        group_meta = (
            obs_keep.groupby("group_id", sort=False, observed=True)
            .agg(
                donor_id=("ind_cov", "first"),
                disease_state=("disease_state", "first"),
                cell_type=("author_cell_type", "first"),
                cells=("group_id", "size"),
            )
            .reset_index()
        )

        print(f"Retained cells: {len(cell_indices):,}; raw genes: {len(genes):,}", flush=True)
        for cell_type in CELL_TYPES:
            cell_mask = obs_keep["author_cell_type"].to_numpy() == cell_type
            ct_indices = cell_indices[cell_mask]
            ct_meta = obs_keep.loc[cell_mask]
            groups = pd.unique(ct_meta["group_id"])
            if not len(groups):
                print(f"Skipping empty cell type {cell_type}")
                continue
            group_codes = pd.Categorical(ct_meta["group_id"], categories=groups).codes
            pb = np.zeros((len(groups), len(genes)), dtype=np.int64)
            print(
                f"{cell_type}: {len(ct_indices):,} cells across {len(groups):,} groups",
                flush=True,
            )
            for start in range(0, len(ct_indices), CHUNK_SIZE):
                stop = min(start + CHUNK_SIZE, len(ct_indices))
                x = adata.raw.X[ct_indices[start:stop], :]
                codes = group_codes[start:stop]
                if sparse.issparse(x):
                    x = x.tocsr()
                    assignment = sparse.csr_matrix(
                        (np.ones(stop - start, dtype=np.int8),
                         (codes, np.arange(stop - start))),
                        shape=(len(groups), stop - start),
                    )
                    summed = assignment @ x
                    pb += summed.toarray().astype(np.int64, copy=False)
                else:
                    # Backed H5AD raw matrices are normally sparse. This
                    # fallback preserves the same cell-to-group summation.
                    np.add.at(pb, codes, np.asarray(x, dtype=np.int64))
                print(f"  {cell_type}: {stop:,}/{len(ct_indices):,} cells", flush=True)

            np.savez_compressed(
                output_dir / f"{cell_type}_pseudobulk_counts.npz",
                counts=pb,
                genes=genes,
                group_ids=np.asarray(groups, dtype=str),
            )
            cm = group_meta[group_meta["cell_type"] == cell_type].copy()
            cm = cm.set_index("group_id").loc[groups].reset_index()
            cm["library_size"] = pb.sum(axis=1)
            cm["detected_genes"] = (pb > 0).sum(axis=1)
            cm.to_csv(output_dir / f"{cell_type}_pseudobulk_metadata.csv", index=False)

        manifest = {
            "source_h5ad": os.path.relpath(h5ad_path.resolve(), Path(__file__).resolve().parent),
            "raw_matrix": "adata.raw.X",
            "raw_gene_symbol_field": "adata.raw.var['feature_name']",
            "cell_types": CELL_TYPES,
            "included_disease_states": STATES,
            "retained_cells": int(len(cell_indices)),
            "raw_genes": int(len(genes)),
            "python": platform.python_version(),
            "anndata": ad.__version__,
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
        }
        (output_dir / "raw_pseudobulk_manifest.json").write_text(
            json.dumps(manifest, indent=2), encoding="utf-8"
        )
        print(f"Raw pseudobulk rebuild complete: {output_dir}", flush=True)
    finally:
        adata.file.close()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parent
    parser.add_argument("--h5ad", type=Path,
                        default=root / "data" / "raw" / "GSE174188.h5ad",
                        help="H5AD input; default is the package data/raw location")
    parser.add_argument("--output-dir", type=Path,
                        default=root / "results" / "raw_pseudobulk",
                        help="Directory for raw pseudobulk counts and metadata")
    ns = parser.parse_args()
    build(ns.h5ad, ns.output_dir)


if __name__ == "__main__":
    main()
