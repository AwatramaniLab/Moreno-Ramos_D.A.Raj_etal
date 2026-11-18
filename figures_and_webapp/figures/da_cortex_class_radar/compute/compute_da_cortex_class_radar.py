"""DA subtype x 13 Hintiryan/Harris cortical classes: striatal voxel overlap of DA and
corticostriatal projection surfaces, fold vs the subtype mean, 95% interval and two-sided BH-FDR
from 100 mouse-resampled refits. Writes frozen/da_cortex_class_fold.csv.
"""

import sys
from pathlib import Path

FIG = Path(__file__).resolve().parents[1]
PKG = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PKG / "common"))

import numpy as np
import pandas as pd

import final_surfaces
from da_overlap import DATA, fold_from_indices, load_da_mouse_bootstrap, load_da_flpo_bootstrap, _bh_fdr
from da_labels import SUBTYPES, CLASS_LABEL

OUT = FIG / "frozen"
XLSX = DATA / "corticostriatal_classification_Hintiriyan and Harris et al.xlsx"


def load_classification():
    raw = pd.read_excel(XLSX, sheet_name="Source Breakdown", header=None)
    is_hdr = raw.apply(lambda r: str(r[0]).strip() == "Classification"
                       and str(r[1]).strip() == "Source", axis=1)
    if not is_hdr.any():
        raise ValueError(f"No 'Classification'/'Source' header row in {XLSX.name}")
    body = raw.iloc[is_hdr.idxmax() + 1:, :3].dropna(subset=[0, 1])
    body.columns = ["cls", "source", "desc"]
    for c in ("cls", "source", "desc"):
        body[c] = body[c].astype(str).str.strip()
    if body["source"].duplicated().any():
        dup = sorted(body.loc[body["source"].duplicated(), "source"])
        raise ValueError(f"Source assigned to more than one class in {XLSX.name}: {dup}")
    order = list(dict.fromkeys(body["cls"]))
    missing = [c for c in order if c not in CLASS_LABEL]
    if missing:
        raise ValueError(f"Class in spreadsheet with no display label: {missing}")
    return (dict(zip(body["source"], body["cls"])), order,
            body.groupby("cls").size().to_dict(), dict(zip(body["source"], body["desc"])))


def compute():
    s2c, CLASS_ORDER, nsrc, _ = load_classification()

    snc = final_surfaces.load_da()
    ctx = final_surfaces.load_ctx()
    levels = sorted(set(snc["level"].unique()) & set(ctx["level"].unique()))
    snc, ctx = snc[snc["level"].isin(levels)], ctx[ctx["level"].isin(levels)]

    da = final_surfaces.voxel_table(snc, "LineCond")
    cx = final_surfaces.voxel_table(ctx, "population")
    common = da.index.intersection(cx.index)
    da, cx = da.loc[common], cx.loc[common]

    subs = [s[0] for s in SUBTYPES]
    A = da[subs].to_numpy(dtype=float)                          # (V, sub)

    flpo_grid, flpo_point, flpo_boot = load_da_flpo_bootstrap()
    flpo_row = {(round(float(x), 3), round(float(y), 3), float(l)): r
                for r, (x, y, l) in enumerate(flpo_grid)}
    int_idx = subs.index("Sox6-AldhFlpo.mCherry")
    frows = np.array([flpo_row.get((round(float(x), 3), round(float(y), 3), float(l)), -1)
                      for (x, y, l) in common])
    fok = frows >= 0

    B = cx.to_numpy(dtype=float)                                # (V, src)
    sources = list(cx.columns)
    V = A.shape[0]

    only_rds = sorted(set(sources) - set(s2c))
    only_xlsx = sorted(set(s2c) - set(sources))
    if only_rds or only_xlsx:
        raise ValueError(f"Crosswalk/RDS mismatch. In RDS only: {only_rds}. "
                         f"In spreadsheet only: {only_xlsx}.")

    cls_idx = {c: j for j, c in enumerate(CLASS_ORDER)}
    G = np.zeros((len(sources), len(CLASS_ORDER)))
    for i, s in enumerate(sources):
        G[i, cls_idx[s2c[s]]] = 1.0

    point = fold_from_indices(A, B, G, np.arange(V))             # (sub, class)

    grid_boot, boot_prob, boot_lines = load_da_mouse_bootstrap()
    NB = min(boot_prob.shape[2], flpo_boot.shape[1])
    row_of = {(round(float(gx), 3), round(float(gy), 3), float(gl)): r
              for r, (gx, gy, gl) in enumerate(grid_boot)}
    common_rows = np.array([row_of[(round(float(x), 3), round(float(y), 3), float(l))]
                            for (x, y, l) in common], dtype=int)
    line_col = {ln: k for k, ln in enumerate(boot_lines)}
    sub_boot_col = [line_col.get(lc.split(".")[0], None) for lc in subs]

    boot = np.empty((NB, len(subs), len(CLASS_ORDER)))
    for b in range(NB):
        A_b = A.copy()
        for i, col in enumerate(sub_boot_col):
            if col is not None:
                A_b[:, i] = boot_prob[common_rows, col, b]
        A_b[fok, int_idx] = flpo_boot[frows[fok], b]
        boot[b] = fold_from_indices(A_b, B, G, np.arange(V))
    lo = np.percentile(boot, 2.5, axis=0)
    hi = np.percentile(boot, 97.5, axis=0)
    p_hi = (1.0 + (boot <= 1.0).sum(axis=0)) / (NB + 1.0)
    p_lo = (1.0 + (boot >= 1.0).sum(axis=0)) / (NB + 1.0)
    p_two = np.minimum(1.0, 2.0 * np.minimum(p_hi, p_lo))
    q = _bh_fdr(p_two.ravel()).reshape(p_two.shape)
    sig = q < 0.05

    print(f"voxels aligned: {V} | sources: {len(sources)} | classes: {len(CLASS_ORDER)} | "
          f"bootstrap refits: {NB} | significant cells: {int(sig.sum())}/{sig.size}")
    print(f"fold range {point.min():.3f}-{point.max():.3f} | "
          f"CI range {lo.min():.3f}-{hi.max():.3f}")

    rows = []
    for i, (lc, label, _) in enumerate(SUBTYPES):
        for j, cls in enumerate(CLASS_ORDER):
            rows.append({"subtype": label, "LineCond": lc, "source_class": cls,
                         "n_sources": int(nsrc[cls]),
                         "fold": float(point[i, j]), "ci_lo": float(lo[i, j]),
                         "ci_hi": float(hi[i, j]), "p_two_sided": float(p_two[i, j]),
                         "q_fdr": float(q[i, j]),
                         "direction": "enriched" if point[i, j] > 1.0 else "depleted",
                         "significant": bool(sig[i, j]),
                         "uncertainty": "mouse_bootstrap",
                         "classification": "Hintiryan2016_Harris2019"})
    df = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "da_cortex_class_fold.csv", index=False)
    print(f"Wrote {OUT / 'da_cortex_class_fold.csv'}")


if __name__ == "__main__":
    compute()
