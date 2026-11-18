"""DA -> SPN -> cortex overlap matrices and enrichment bootstraps. Writes the tables in frozen/."""

import sys
from pathlib import Path

FIG = Path(__file__).resolve().parents[1]
PKG = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PKG / "common"))
sys.path.insert(0, str(FIG / "code"))
sys.path.insert(0, str(PKG / "figures" / "da_cortex_class_radar" / "compute"))

import numpy as np
import pandas as pd

import final_surfaces
from final_surfaces import voxel_table
from da_overlap import _bh_fdr, load_da_mouse_bootstrap
from compute_da_cortex_class_radar import load_classification
from cartoon_common import ALL_FAMILIES, DA_ORDER

OUT = FIG / "frozen"
DA_NAME_FIX = {"Aldh1a1": "Aldh1a1+"}
N_BOOT = 2000
N_TILE = 4
BOOT_SEED = 0


def _row_norm(M):
    s = M.sum(1, keepdims=True)
    return M / np.where(s > 0, s, 1.0)


def _da_boot(vox, A):
    """Mouse-resampled DA surfaces on the given voxels: (refit, voxel, DA)."""
    grid, prob, lines = load_da_mouse_bootstrap()
    row_of = {(round(float(x), 3), round(float(y), 3), float(l)): r
              for r, (x, y, l) in enumerate(grid)}
    inv = {v: k for k, v in DA_NAME_FIX.items()}
    order = [lines.index(inv.get(d, d)) for d in DA_ORDER]
    rows = np.array([row_of.get((round(float(x), 3), round(float(y), 3), float(l)), -1)
                     for x, y, l in vox])
    ok = rows >= 0
    boot = np.transpose(prob[np.where(ok, rows, 0)][:, order, :], (2, 0, 1))
    boot[:, ~ok, :] = A[~ok]
    return boot


def _enrichment(share, A, vox):
    """Fold vs the DA mean, 95% interval and one-sided BH-FDR over the mouse refits."""
    def fold(Am):
        P = share(Am)
        return P / P.mean(0, keepdims=True)

    point = fold(A)
    boot = np.stack([fold(Ab) for Ab in _da_boot(vox, A)])
    p = (1.0 + (boot <= 1.0).sum(0)) / (len(boot) + 1.0)
    q = _bh_fdr(p.ravel()).reshape(p.shape)
    return point, np.percentile(boot, 2.5, axis=0), np.percentile(boot, 97.5, axis=0), p, q


def da_msn_enrichment(da, ms):
    vox = da.index.intersection(ms.index)
    A, B = da.loc[vox].to_numpy(float), ms.loc[vox].to_numpy(float)
    point, lo, hi, p, q = _enrichment(lambda Am: _row_norm(Am.T @ B), A, vox)
    rows = [{"DA": d, "MSN_population": pop, "fold": point[i, j], "ci_lo": lo[i, j],
             "ci_hi": hi[i, j], "p_one_sided": p[i, j], "q_fdr": q[i, j],
             "significant": bool(point[i, j] > 1.0 and q[i, j] < 0.05)}
            for i, d in enumerate(DA_ORDER) for j, pop in enumerate(ms.columns)]
    pd.DataFrame(rows).to_csv(OUT / "da_msn_enrichment_bootstrap.csv", index=False)


def da_cortex_enrichment(da, cx, src2fam):
    vox = da.index.intersection(cx.index)
    A, B = da.loc[vox].to_numpy(float), cx.loc[vox].to_numpy(float)
    G = np.array([[float(src2fam[s] == f) for f in ALL_FAMILIES] for s in cx.columns])

    def share(Am):
        return _row_norm(_row_norm(Am.T @ B) @ G)

    pd.DataFrame(_row_norm(A.T @ B), index=DA_ORDER, columns=list(cx.columns)).to_csv(
        OUT / "da_to_source_matrix.csv")
    Pm = share(A)
    pd.DataFrame(Pm, index=DA_ORDER, columns=ALL_FAMILIES).to_csv(OUT / "da_to_macro_matrix.csv")
    point, lo, hi, p, q = _enrichment(share, A, vox)
    rows = [{"DA": d, "family": f, "share": Pm[i, j], "fold": point[i, j], "ci_lo": lo[i, j],
             "ci_hi": hi[i, j], "p_one_sided": p[i, j], "q_fdr": q[i, j],
             "significant": bool(point[i, j] > 1.0 and q[i, j] < 0.05),
             "trend": bool(point[i, j] > 1.0 and 0.05 <= q[i, j] < 0.10)}
            for i, d in enumerate(DA_ORDER) for j, f in enumerate(ALL_FAMILIES)]
    pd.DataFrame(rows).to_csv(OUT / "da_cortex_enrichment_bootstrap.csv", index=False)


def msn_cortex(ms, cx, src2fam):
    vox = ms.index.intersection(cx.index)
    A, B = ms.loc[vox].to_numpy(float), cx.loc[vox].to_numpy(float)
    pops, sources = [str(c) for c in ms.columns], [str(c) for c in cx.columns]
    (pd.DataFrame(_row_norm(A.T @ B), index=pd.Index(pops, name="MSN_population"), columns=sources)
       .sort_index().sort_index(axis=1).to_csv(OUT / "msn_to_cortex_matrix_P_cortex_given_MSN.csv"))

    families = sorted(set(src2fam.values()))
    G = np.array([[float(src2fam[s] == f) for f in families] for s in sources])
    idx = vox.to_frame(index=False)
    xb = pd.qcut(idx["x_r"], N_TILE, labels=False, duplicates="drop")
    yb = pd.qcut(idx["y_r"], N_TILE, labels=False, duplicates="drop")
    block_id = (idx["level"].astype(str) + "_" + xb.astype(str) + "_" + yb.astype(str)).to_numpy()
    blocks = [np.where(block_id == b)[0] for b in np.unique(block_id)]
    rng = np.random.default_rng(BOOT_SEED)
    boot = np.empty((N_BOOT, len(pops), len(families)))
    for b in range(N_BOOT):
        i = np.concatenate([blocks[c] for c in rng.integers(0, len(blocks), size=len(blocks))])
        boot[b] = _row_norm(_row_norm(A[i].T @ B[i]) @ G)
    np.savez_compressed(OUT / "msn_cortex_family_bootstrap_reps.npz", boot=boot.astype(np.float32),
                        pops=np.array(pops), families=np.array(families))


def compute():
    OUT.mkdir(parents=True, exist_ok=True)
    snc = final_surfaces.load_da()
    snc = snc[snc["condition"] == "eYFP"].copy()
    snc["Line"] = snc["Line"].astype(str).replace(DA_NAME_FIX)
    da = voxel_table(snc, "Line")[DA_ORDER]
    ms = voxel_table(final_surfaces.load_msn(), "population")
    cx = voxel_table(final_surfaces.load_ctx(), "population")

    src2fam, _, _, desc = load_classification()
    sources = sorted(str(c) for c in cx.columns)
    if set(sources) != set(src2fam):
        raise ValueError(f"Classification table and surfaces disagree: {sorted(set(sources) ^ set(src2fam))}")
    pd.DataFrame([{"cortical_source": s, "cortical_family": src2fam[s],
                   "cortical_family_name": desc[s], "cortical_macrogroup": src2fam[s]}
                  for s in sources]).to_csv(OUT / "cortical_source_family_mapping.csv", index=False)

    da_msn_enrichment(da, ms)
    da_cortex_enrichment(da, cx, src2fam)
    msn_cortex(ms, cx, src2fam)


if __name__ == "__main__":
    compute()
