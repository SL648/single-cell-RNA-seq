"""
Rebuild CM / EC pseudobulk from the ORIGINAL .h5ad, aggregated by
donor_id x tissue x cell type (the finest region level). Raw UMI counts
are read from raw/X. Memory-light: reads raw/X in chunks with h5py, so it
does not need to load all ~881k nuclei into RAM.

The R scripts then collapse tissue columns into either
  - broad LV  (Region_x == "LV": LV free wall + septum + apex)  vs RV, or
  - LV free wall only (tissue == "heart left ventricle")       vs RV,
and apply the >=100-cell threshold AFTER collapsing.

Usage:
  python 01_build_pseudobulk_by_tissue.py  path/to/Science_single_cell.h5ad  out_dir

Outputs in out_dir (one set per cell type, prefix CM / EC):
  <ct>_tissue.counts.mtx   genes x samples (Matrix Market, integer)
  <ct>_tissue.genes.tsv    Ensembl id <tab> feature_name
  <ct>_tissue.samples.tsv  sample ids  (donor__tissue)
  <ct>_tissue.meta.csv     per sample: donor_id, tissue, Region_x, disease,
                           Primary.Genetic.Diagnosis, sex, Sample, n_cells
  obs_crosstab_Region_x_by_tissue.csv   sanity table
  donor_level_consistency.csv           donor fields that vary within donor (should be empty)
"""
import os, sys
import numpy as np
import pandas as pd
import h5py
import scipy.sparse as sp
from scipy.io import mmwrite

CELLTYPES = {"CM": "cardiac muscle cell", "EC": "endothelial cell"}
DONOR_FIELDS = ["disease", "Primary.Genetic.Diagnosis", "sex"]
SAMPLE_FIELDS = ["Region_x", "Sample"]
CHUNK = 20000


def _decode(a):
    a = np.asarray(a)
    if a.dtype.kind in ("S", "O"):
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a], dtype=object)
    return a


def read_obs_col(f, name):
    obs = f["obs"]
    if name not in obs:
        return None
    node = obs[name]
    if isinstance(node, h5py.Group):  # anndata >= 0.8 categorical
        cats = _decode(node["categories"][...])
        codes = node["codes"][...]
        out = np.empty(codes.shape[0], dtype=object)
        ok = codes >= 0
        out[ok] = cats[codes[ok]]
        out[~ok] = None
        return out
    vals = node[...]
    if "categories" in node.attrs:  # anndata < 0.8 categorical
        cats = _decode(f[node.attrs["categories"]][...])
        out = np.empty(vals.shape[0], dtype=object)
        ok = vals >= 0
        out[ok] = cats[vals[ok]]
        out[~ok] = None
        return out
    return _decode(vals)


def read_var(f):
    var = f["raw/var"]
    idx_key = var.attrs.get("_index", "_index")
    if isinstance(idx_key, bytes):
        idx_key = idx_key.decode()
    ens = _decode(var[idx_key][...])
    if "feature_name" in var:
        node = var["feature_name"]
        if isinstance(node, h5py.Group):
            sym = _decode(node["categories"][...])[node["codes"][...]]
        elif "categories" in node.attrs:
            sym = _decode(f[node.attrs["categories"]][...])[node[...]]
        else:
            sym = _decode(node[...])
    else:
        sym = ens
    return ens, sym


def main(h5ad, outdir):
    os.makedirs(outdir, exist_ok=True)
    with h5py.File(h5ad, "r") as f:
        if "raw" not in f or "X" not in f["raw"]:
            sys.exit("raw/X not found: this file has no raw counts slot")
        obs = pd.DataFrame({c: read_obs_col(f, c) for c in
                            ["cell_type", "donor_id", "tissue"] + DONOR_FIELDS + SAMPLE_FIELDS})
        missing = [c for c in obs.columns if obs[c].isna().all()]
        if missing:
            print("WARNING obs columns missing/empty:", missing)
        n_cells = obs.shape[0]
        ens, sym = read_var(f)
        n_genes = len(ens)
        print(f"{n_cells} cells x {n_genes} raw genes")

        pd.crosstab([obs["cell_type"].where(obs["cell_type"].isin(CELLTYPES.values()), "other"),
                     obs["Region_x"]], obs["tissue"]).to_csv(
            os.path.join(outdir, "obs_crosstab_Region_x_by_tissue.csv"))

        # donor-level fields must be constant within donor
        bad = []
        for c in DONOR_FIELDS:
            nun = obs.groupby("donor_id", observed=True)[c].nunique(dropna=False)
            for d in nun[nun > 1].index:
                bad.append((d, c, "|".join(map(str, obs.loc[obs.donor_id == d, c].unique()))))
        pd.DataFrame(bad, columns=["donor_id", "field", "values"]).to_csv(
            os.path.join(outdir, "donor_level_consistency.csv"), index=False)

        # group id per cell: (celltype, donor, tissue)
        ct_short = np.full(n_cells, None, dtype=object)
        for k, v in CELLTYPES.items():
            ct_short[obs["cell_type"].values == v] = k
        sel = pd.notna(ct_short) & pd.notna(obs["donor_id"].values) & pd.notna(obs["tissue"].values)
        key = pd.Series(np.where(sel, pd.Series(ct_short).astype(str) + "||" + obs["donor_id"].astype(str)
                                 + "||" + obs["tissue"].astype(str), ""))
        codes, uniq = pd.factorize(key.where(sel, None))
        n_groups = len(uniq)
        print(f"{n_groups} celltype x donor x tissue groups")

        X = f["raw/X"]
        enc = X.attrs.get("encoding-type", X.attrs.get("h5sparse_format", "csr_matrix"))
        if isinstance(enc, bytes):
            enc = enc.decode()
        print("raw/X encoding:", enc)
        acc = np.zeros((n_groups, n_genes), dtype=np.float64)
        indptr = X["indptr"][...]
        if "csr" in enc:
            for s in range(0, n_cells, CHUNK):
                e = min(s + CHUNK, n_cells)
                c = codes[s:e]
                rows = np.where(c >= 0)[0]
                if rows.size == 0:
                    continue
                a, b = indptr[s], indptr[e]
                blk = sp.csr_matrix((X["data"][a:b], X["indices"][a:b], indptr[s:e + 1] - a),
                                    shape=(e - s, n_genes))
                G = sp.csr_matrix((np.ones(rows.size), (c[rows], rows)), shape=(n_groups, e - s))
                acc += (G @ blk).toarray()
                print(f"  rows {e}/{n_cells}", end="\r")
        elif "csc" in enc:
            ok = np.where(codes >= 0)[0]
            G = sp.csr_matrix((np.ones(ok.size), (codes[ok], ok)), shape=(n_groups, n_cells))
            for s in range(0, n_genes, 500):
                e = min(s + 500, n_genes)
                a, b = indptr[s], indptr[e]
                blk = sp.csc_matrix((X["data"][a:b], X["indices"][a:b], indptr[s:e + 1] - a),
                                    shape=(n_cells, e - s))
                acc[:, s:e] = (G @ blk).toarray()
                print(f"  genes {e}/{n_genes}", end="\r")
        else:
            sys.exit(f"unsupported raw/X encoding {enc}")
        print()

    if not np.allclose(acc, np.round(acc)):
        print("WARNING: summed raw/X is not integer -- raw/X may not be raw counts")
    acc = np.round(acc).astype(np.int64)

    parts = pd.Series(uniq).str.split(r"\|\|", expand=True)
    parts.columns = ["ct", "donor_id", "tissue"]
    obs_sel = obs[sel].copy()
    obs_sel["gid"] = codes[sel]
    ncell = obs_sel.groupby("gid").size()
    first = obs_sel.groupby("gid")[DONOR_FIELDS + SAMPLE_FIELDS].agg(
        lambda s: "|".join(sorted(set(map(str, s)))))

    for ct in CELLTYPES:
        gi = np.where(parts["ct"].values == ct)[0]
        meta = parts.iloc[gi][["donor_id", "tissue"]].copy()
        meta = meta.join(first.loc[gi])
        meta["n_cells"] = ncell.loc[gi].values
        meta.index = (meta["donor_id"] + "__" + meta["tissue"].str.replace(" ", "_")).values
        meta.index.name = "sample_id"
        order = np.lexsort((meta["tissue"].values, meta["donor_id"].values))
        meta = meta.iloc[order]
        gi = gi[order]
        mmwrite(os.path.join(outdir, f"{ct}_tissue.counts.mtx"), sp.coo_matrix(acc[gi].T),
                field="integer")
        pd.DataFrame({"ens": ens, "sym": sym}).to_csv(
            os.path.join(outdir, f"{ct}_tissue.genes.tsv"), sep="\t", index=False, header=False)
        pd.Series(meta.index).to_csv(os.path.join(outdir, f"{ct}_tissue.samples.tsv"),
                                     sep="\t", index=False, header=False)
        meta.to_csv(os.path.join(outdir, f"{ct}_tissue.meta.csv"))
        print(ct, ":", meta.shape[0], "donor x tissue samples,", meta["n_cells"].sum(), "cells")
        print(pd.crosstab(meta["Region_x"], meta["tissue"]))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
