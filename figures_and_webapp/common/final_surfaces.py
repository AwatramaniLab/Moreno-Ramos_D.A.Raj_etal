"""Reader for the projection surfaces in data/final/: probability scale, SNc mask."""

from pathlib import Path

import numpy as np
import pandas as pd
import pyreadr
from scipy.special import expit

ROOT = Path(__file__).resolve().parents[1]
FINAL = ROOT / "data" / "final"
CLEAN = FINAL / "clean"
XY_DECIMALS = 3


def _read(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"{path} missing. Run `make prep` first.")
    return next(iter(pyreadr.read_r(str(path)).values()))


def _key_cols(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["x_r"] = df["x"].round(XY_DECIMALS)
    df["y_r"] = df["y"].round(XY_DECIMALS)
    df["level"] = df["level"].astype(float)
    return df


def load_da() -> pd.DataFrame:
    """DA projection surfaces, SNc injections."""
    df = _key_cols(_read(FINAL / "all.DA.projection.splines.rds"))
    df = df[df["Injection"] == "SNc"].copy()
    df["prob"] = expit(df["zhat"].to_numpy(dtype=float))
    df["LineCond"] = (df["Line"].astype(str) + "." + df["condition"].astype(str))
    return _mask(df)


def load_msn() -> pd.DataFrame:
    """SPN projection surfaces."""
    return _prob_scale(CLEAN / "MSN.updated.splines.rds")


def load_ctx() -> pd.DataFrame:
    """Corticostriatal projection surfaces."""
    return _prob_scale(CLEAN / "cortico.updated.splines.rds")


def _prob_scale(path: Path) -> pd.DataFrame:
    df = _key_cols(_read(path))
    p = df["zhat"].to_numpy(dtype=float)
    if not np.isfinite(p).all() or p.min() < 0.0 or p.max() > 1.0:
        raise ValueError(f"{path.name}: zhat is not on the probability scale")
    df["prob"] = p
    return _mask(df)


def _mask(df: pd.DataFrame) -> pd.DataFrame:
    m = _key_cols(_read(FINAL / "SNc.mask.rds"))
    keys = set(zip(m["x_r"], m["y_r"], m["level"]))
    keep = pd.Series(list(zip(df["x_r"], df["y_r"], df["level"])),
                     index=df.index).isin(keys)
    return df.loc[keep].copy()


def voxel_table(df: pd.DataFrame, group_col: str) -> pd.DataFrame:
    """(voxel x group) probability matrix, mean over duplicate rows."""
    return (df.groupby([group_col, "x_r", "y_r", "level"], observed=True)["prob"]
              .mean().unstack(group_col).fillna(0.0))
