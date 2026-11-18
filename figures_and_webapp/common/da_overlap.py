"""Mouse-resampled DA surfaces, overlap fold and BH-FDR shared by the figure compute scripts."""

from pathlib import Path

import numpy as np
import pandas as pd
import pyreadr

DATA = Path(__file__).resolve().parents[1] / "data" / "updated"


def _bh_fdr(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)
    n = len(p)
    q = np.empty(n)
    prev = 1.0
    for rank, i in enumerate(order[::-1]):
        k = n - rank
        prev = min(prev, p[i] * n / k)
        q[i] = prev
    return q


def fold_from_indices(A: np.ndarray, B: np.ndarray, G: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """Fold of P(class | DA subtype) vs its mean over subtypes."""
    raw = A[idx].T @ B[idx]                                     # (sub, src)
    Psrc = raw / np.where(raw.sum(1, keepdims=True) > 0, raw.sum(1, keepdims=True), 1.0)
    Pdom = Psrc @ G                                            # (sub, class)
    Pdom = Pdom / np.where(Pdom.sum(1, keepdims=True) > 0, Pdom.sum(1, keepdims=True), 1.0)
    return Pdom / Pdom.mean(axis=0, keepdims=True)             # fold vs subtype mean


def load_da_mouse_bootstrap():
    """Mouse-resampled DA surfaces (SNc, eYFP, 5 lines): grid, prob (voxel, line, refit), lines."""
    der = DATA / "derived"
    npz = der / "da_mouse_bootstrap.npz"
    if npz.exists():
        z = np.load(npz, allow_pickle=True)
        return z["grid"].astype(float), z["prob"].astype(float), [str(s) for s in z["lines"]]
    rds, csv = der / "boot_da_full.rds", der / "canonical_grid.csv"
    dfb = next(iter(pyreadr.read_r(str(rds)).values()))
    grid = pd.read_csv(csv)[["x_r", "y_r", "level"]].to_numpy(float)
    lines = ["Sox6", "Aldh1a1", "Anxa1", "Calb1", "Vglut2"]
    NB = dfb.shape[1] // len(lines)
    prob = np.empty((len(dfb), len(lines), NB), dtype=np.float32)
    for b in range(NB):
        for k, ln in enumerate(lines):
            prob[:, k, b] = dfb[f"b{b + 1:03d}_{ln}"].to_numpy()
    np.savez_compressed(npz, grid=grid, prob=prob, lines=np.array(lines))
    return grid, prob.astype(float), lines


def load_da_flpo_bootstrap():
    """Mouse-resampled Sox6-AldhFlpo surface: grid, point, boot (voxel, refit)."""
    der = DATA / "derived"
    npz = der / "da_flpo_bootstrap.npz"
    if npz.exists():
        z = np.load(npz, allow_pickle=True)
        return z["grid"].astype(float), z["point"].astype(float), z["boot"].astype(float)
    pt_csv, boot_rds = der / "da_flpo_point.csv", der / "da_flpo_boot.rds"
    pt = pd.read_csv(pt_csv)
    dfb = next(iter(pyreadr.read_r(str(boot_rds)).values()))
    bcols = [c for c in dfb.columns if c.startswith("b")]
    grid = dfb[["x_r", "y_r", "level"]].to_numpy(float)          # grid + boot share row order
    boot = dfb[bcols].to_numpy(np.float32)
    ptm = {(round(float(x), 3), round(float(y), 3), float(l)): float(p)
           for x, y, l, p in zip(pt.x_r, pt.y_r, pt.level, pt.prob)}
    point = np.array([ptm[(round(float(x), 3), round(float(y), 3), float(l))]
                      for (x, y, l) in grid], dtype=np.float32)
    np.savez_compressed(npz, grid=grid, point=point, boot=boot)
    return grid, point.astype(float), boot.astype(float)
