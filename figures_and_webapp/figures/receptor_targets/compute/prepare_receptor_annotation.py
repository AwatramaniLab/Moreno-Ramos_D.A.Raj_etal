#!/usr/bin/env python3
"""Build frozen/receptor_annotation.csv (receptor class, family, approval tier) from GtoPdb."""
import urllib.request
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE.parent / "frozen"; CACHE.mkdir(exist_ok=True)
BASE = "https://www.guidetopharmacology.org/DATA"
REC = {"gpcr": "GPCR", "lgic": "LGIC", "catalytic_receptor": "Catalytic", "nhr": "NHR"}


def fetch(name):
    dst = CACHE / f"gtopdb_{name}"
    if not dst.exists():
        print(f"downloading {name} ...")
        urllib.request.urlretrieve(f"{BASE}/{name}", dst)
    return dst


def main():
    tf = pd.read_csv(fetch("targets_and_families.csv"), skiprows=1)
    inx = pd.read_csv(fetch("interactions.csv"), skiprows=1, low_memory=False)

    gr = tf[tf["Type"].isin(REC)].dropna(subset=["MGI symbol"]).sort_values("Type").drop_duplicates("MGI symbol")
    ann = gr[["MGI symbol", "Type", "Family name"]].rename(
        columns={"MGI symbol": "gene", "Type": "type", "Family name": "family"})
    ann["type"] = ann["type"].map(REC)

    tid2mgi = dict(zip(gr["Target id"], gr["MGI symbol"]))
    inx["appr"] = inx["Approved"].astype(str).str.lower().isin(["true", "t", "yes", "1"])
    gid = inx.groupby("Target ID").agg(n_int=("Ligand", "size"), n_appr=("appr", "sum")).reset_index()
    gid["mgi"] = gid["Target ID"].map(tid2mgi)
    per = gid.dropna(subset=["mgi"]).groupby("mgi").agg(n_ligands=("n_int", "sum"), n_approved=("n_appr", "sum"))

    def tier(g):
        if g in per.index:
            if per.loc[g, "n_approved"] > 0: return "APPROVED"
            if per.loc[g, "n_ligands"] > 0: return "LIGAND"
        return "ORPHAN"

    ann["tier"] = ann["gene"].map(tier)
    ann["n_ligands"] = ann["gene"].map(lambda g: int(per.loc[g, "n_ligands"]) if g in per.index else 0)
    ann["n_approved"] = ann["gene"].map(lambda g: int(per.loc[g, "n_approved"]) if g in per.index else 0)
    ann.to_csv(CACHE / "receptor_annotation.csv", index=False)
    print(f"wrote frozen/receptor_annotation.csv  ({len(ann)} receptors)")
    print(ann["tier"].value_counts().to_dict())


if __name__ == "__main__":
    main()
