"""
All-cell-type summaries for Chapter 3 Figures 1-3 (one chunked pass over raw/X).
Usage: python 60_all_celltype_summaries.py path/to/h5ad
Outputs (chapter3_figures_2026Dec/data/):
  umap_subsample.csv.gz          150,000 random nuclei: UMAP1/2, cell_type, Region_x, tissue, disease, group
  sample_counts.csv              nuclei and donors per cell_type x group x Region_x
  dot_by_sample.csv.gz           per cell_type x donor x Region_x x gene: n_nuclei, n_detected, sum log-normalised
                                 expression (log1p(counts / total UMI * 1e4)); target genes = PDE family + final mech list
group: donor (disease == normal), DCM (disease == dilated cardiomyopathy), other (ARVC, NCCM)
"""
import os, sys
import numpy as np, pandas as pd, h5py, scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from importlib import import_module
b = import_module("01_build_pseudobulk_by_tissue")
OUT = "chapter3_figures_2026Dec/data"; os.makedirs(OUT, exist_ok=True)
PDE = ["PDE1A", "PDE1B", "PDE1C", "PDE2A", "PDE3A", "PDE3B", "PDE4A", "PDE4B", "PDE4C", "PDE4D", "PDE5A", "PDE7A", "PDE8A", "PDE8B", "PDE9A"]
MECH = pd.read_csv("mech_list_2026Dec/mech_main_list_FINAL.csv").gene.tolist()
GENES = PDE + MECH

with h5py.File(sys.argv[1], "r") as f:
    obs = pd.DataFrame({c: b.read_obs_col(f, c) for c in ["cell_type", "donor_id", "tissue", "Region_x", "disease"]})
    obs["group"] = obs.disease.map({"normal": "donor", "dilated cardiomyopathy": "DCM"}).fillna("other")
    um = f["obsm/X_umap"][...]
    rng = np.random.default_rng(1); i = np.sort(rng.choice(len(obs), 150000, replace=False))
    u = obs.iloc[i].copy(); u["UMAP1"] = um[i, 0]; u["UMAP2"] = um[i, 1]
    u.to_csv(os.path.join(OUT, "umap_subsample.csv.gz"), index=False, compression="gzip")
    sc = obs.groupby(["cell_type", "group", "Region_x"]).agg(n_nuclei=("donor_id", "size"), n_donors=("donor_id", "nunique")).reset_index()
    sc.to_csv(os.path.join(OUT, "sample_counts.csv"), index=False)
    ens, sym = b.read_var(f); sym = pd.Series(sym)
    gi = np.array([int(np.where(sym.values == g)[0][0]) for g in GENES])
    key = obs.cell_type.astype(str) + "||" + obs.donor_id.astype(str) + "||" + obs.Region_x.astype(str)
    codes, uniq = pd.factorize(key)
    X = f["raw/X"]; indptr = X["indptr"][...]; n = len(obs); ng = len(sym)
    det = np.zeros((len(uniq), len(GENES))); lsum = np.zeros((len(uniq), len(GENES)))
    for s in range(0, n, 20000):
        e = min(s + 20000, n)
        a, bb = indptr[s], indptr[e]
        blk = sp.csr_matrix((X["data"][a:bb], X["indices"][a:bb], indptr[s:e + 1] - a), shape=(e - s, ng))
        tot = np.asarray(blk.sum(axis=1)).ravel(); tot[tot == 0] = 1
        sub = blk[:, gi].toarray()
        G = sp.csr_matrix((np.ones(e - s), (codes[s:e], np.arange(e - s))), shape=(len(uniq), e - s))
        det += G @ (sub > 0).astype(float)
        lsum += G @ np.log1p(sub / tot[:, None] * 1e4)
        print(f"  {e}/{n}", end="\r")
    print()
parts = pd.Series(uniq).str.split(r"\|\|", expand=True); parts.columns = ["cell_type", "donor_id", "Region_x"]
nn = np.bincount(codes, minlength=len(uniq))
grp = obs.groupby("donor_id").group.first()
rows = []
for j, g in enumerate(GENES):
    d = parts.copy(); d["group"] = grp.loc[d.donor_id].values; d["gene"] = g
    d["n_nuclei"] = nn; d["n_detected"] = det[:, j]; d["sum_lognorm"] = lsum[:, j]
    rows.append(d)
pd.concat(rows).to_csv(os.path.join(OUT, "dot_by_sample.csv.gz"), index=False, compression="gzip")
print("done", len(uniq), "cell_type x donor x region groups")
