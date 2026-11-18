"""Receptor expression tables per DA subtype from the mouse DA atlas h5ad. Writes frozen/.

Usage: python compute_receptor_tables.py ATLAS.h5ad [layer]
layer: count matrix to use, default layers['sct_corrected']; X for raw counts.
CP10K + log1p, per-subtype mean and fraction detected, per-gene z across subtypes,
one-vs-rest Wilcoxon with BH-FDR over the receptor panel.
"""
import sys
from pathlib import Path

import numpy as np, pandas as pd, scanpy as sc
from scipy.stats import false_discovery_control as bh
np.random.seed(0)

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parent / "frozen"
H5AD = Path(sys.argv[1])
LAYER = sys.argv[2] if len(sys.argv) > 2 else "sct_corrected"
ANN = pd.read_csv(FROZEN / "receptor_annotation.csv")
CW = pd.read_csv(FROZEN / "subtype_crosswalk.csv")
ORDER = list(CW["subtype"])
FDR, DET, NCOL_PER = 0.05, 0.10, 2


def compute():
    a = sc.read_h5ad(H5AD)
    if LAYER != "X":
        a.X = a.layers[LAYER].copy()
    print(f"[compute_receptor_tables] {H5AD.name}, counts = {LAYER}")
    a = a[a.obs["subtype"].astype(str).isin(set(ORDER))].copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    a.obs["subtype"] = a.obs["subtype"].astype("category")
    subs = list(a.obs["subtype"].cat.categories)
    rec = [g for g in ANN["gene"] if g in set(a.var_names)]
    X = a[:, rec].X.tocsc(); codes = a.obs["subtype"].cat.codes.values
    mean = np.zeros((len(subs), len(rec))); pct = np.zeros_like(mean)
    for i in range(len(subs)):
        m = codes == i; sub = X[m]
        mean[i] = np.asarray(sub.mean(0)).ravel(); pct[i] = np.asarray((sub > 0).mean(0)).ravel()
    mean = pd.DataFrame(mean, index=subs, columns=rec); pct = pd.DataFrame(pct, index=subs, columns=rec)
    z = (mean - mean.mean(0)) / (mean.std(0, ddof=0) + 1e-9)
    sc.tl.rank_genes_groups(a, "subtype", method="wilcoxon")
    de = []
    for s in subs:
        d = sc.get.rank_genes_groups_df(a, group=s); d = d[d["names"].isin(set(rec))].copy(); d["subtype"] = s
        de.append(d)
    de = pd.concat(de, ignore_index=True)
    de["fdr"] = np.nan; ok = de["pvals"].notna(); de.loc[ok, "fdr"] = bh(de.loc[ok, "pvals"].values)
    de["spec_z"] = [z.loc[r.subtype, r.names] for r in de.itertuples()]
    de["pct_in"] = [pct.loc[r.subtype, r.names] for r in de.itertuples()]
    return pct, z, de


def select_columns(de):
    cols, seen = [], set()
    for s in ORDER:
        d = de[(de.subtype == s) & (de.logfoldchanges > 0) & (de.fdr < FDR) & (de.pct_in > DET)]
        picked = 0
        for g in d.sort_values("spec_z", ascending=False)["names"]:
            if g not in seen:
                cols.append(g); seen.add(g); picked += 1
            if picked >= NCOL_PER:
                break
    return cols


if __name__ == "__main__":
    pct, z, de = compute()
    cols = select_columns(de)
    print(f"matrix columns ({len(cols)}):", cols)
    z.to_csv(FROZEN / "receptor_z.csv")
    pct.to_csv(FROZEN / "receptor_pct.csv")
    pd.DataFrame({"gene": cols}).to_csv(FROZEN / "figure_columns.csv", index=False)
