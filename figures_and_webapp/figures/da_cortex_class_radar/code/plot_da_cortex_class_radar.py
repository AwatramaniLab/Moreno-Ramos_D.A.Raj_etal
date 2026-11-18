"""Per-subtype radar grid from frozen/da_cortex_class_fold.csv."""

import sys
from pathlib import Path

FIG = Path(__file__).resolve().parents[1]
PKG = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PKG / "common"))

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import figio
from da_labels import SUBTYPES, CLASS_LABEL

FROZEN = FIG / "frozen"
OUT = FIG / "output"
ACCENT = "#c2410c"


class RadialAxis:
    """Maps fold to plot radius."""

    def __init__(self, key, blurb, fmin, fmax, ticks, core, slope, margin):
        self.key, self.blurb = key, blurb
        self.fmin, self.fmax, self.ticks, self.slope = fmin, fmax, ticks, slope
        self.core = core
        self._lo, self._hi = np.log2(self.core[0]), np.log2(self.core[1])
        self._base = slope * (self._lo - np.log2(fmin))
        self.margin = margin

    def r(self, fold):
        x = np.log2(np.clip(np.asarray(fold, dtype=float), self.fmin, self.fmax))
        return (self._base + (np.clip(x, self._lo, self._hi) - self._lo)
                + self.slope * (np.maximum(x - self._hi, 0) - np.maximum(self._lo - x, 0)))

    @property
    def ymax(self):
        return float(self.r(self.fmax)) + self.margin

    def shade_tails(self, ax):
        th = np.linspace(0, 2 * np.pi, 240)
        ax.fill_between(th, 0, float(self.r(self.core[0])), color="#f1f1f1", zorder=0)
        ax.fill_between(th, float(self.r(self.core[1])), self.ymax, color="#f1f1f1", zorder=0)


PIECEWISE_AXIS = RadialAxis(
    "piecewise", "PIECEWISE AXIS: 0.5x-2x at the same scale as the raw axis, tails "
                 "compressed to 35% (grey bands) so every point sits at its true value",
    fmin=0.19, fmax=2.7, ticks=[0.25, 0.5, 0.7, 1.0, 1.4, 2.0],
    core=(0.5, 2.0), slope=0.35, margin=0.10)


def _angles(n):
    return np.linspace(0, 2 * np.pi, n, endpoint=False)


def _setup_polar(ax, axis, class_order, nsrc, show_rticklabels=True, label_size=6.4):
    ang = _angles(len(class_order))
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)          # classes proceed clockwise
    ax.set_rorigin(0)
    ax.set_ylim(0, axis.ymax)
    axis.shade_tails(ax)
    ax.set_xticks(ang)
    ax.set_xticklabels([f"{CLASS_LABEL[c]} ({nsrc[c]})" for c in class_order],
                       fontsize=label_size, fontweight="bold", color="#444")
    ax.set_yticks([float(axis.r(t)) for t in axis.ticks])
    ax.tick_params(axis="x", pad=9)
    if show_rticklabels:
        core_lo, core_hi = axis.core
        ax.set_yticklabels([f"{t:g}x" for t in axis.ticks], fontsize=6.5,
                           fontweight="bold", color="#666")
        for t, lbl in zip(axis.ticks, ax.get_yticklabels()):
            if t < core_lo or t > core_hi:
                lbl.set_color("#aaaaaa")
            lbl.set_bbox(dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.6))
        ax.set_rlabel_position(180)
    else:
        ax.set_yticklabels([])
    th = np.linspace(0, 2 * np.pi, 200)
    ax.plot(th, np.full_like(th, float(axis.r(1.0))), color="#555", lw=1.0,
            ls=(0, (4, 3)), zorder=2)
    ax.grid(color="#dddddd", lw=0.6)
    ax.spines["polar"].set_visible(False)


def _closed(vals, ang):
    return np.r_[vals, vals[:1]], np.r_[ang, ang[:1]]


MIN_LABEL_SEP = 0.30


def _annotate_offscale(ax, axis, ang, vals, color):
    ymax = axis.ymax
    top = float(axis.r(axis.fmax))

    def sep(t1, r1, t2, r2):
        return np.sqrt(r1 ** 2 + r2 ** 2 - 2 * r1 * r2 * np.cos(t1 - t2)) / ymax

    for sel, radii in ((np.where(np.asarray(vals) < axis.fmin)[0], (0.30 * ymax, 0.13 * ymax)),
                       (np.where(np.asarray(vals) > axis.fmax)[0], (top - 0.20, top - 0.55))):
        placed = []
        for j in sel:
            r = next((cand for cand in radii
                      if all(sep(ang[j], cand, t, rp) > MIN_LABEL_SEP for t, rp in placed)),
                     radii[-1])
            ax.annotate(f"{vals[j]:.2g}x", xy=(ang[j], r),
                        ha="center", va="center", fontsize=7, fontweight="bold",
                        color=color, zorder=8,
                        bbox=dict(boxstyle="round,pad=0.18", facecolor="white",
                                  edgecolor=color, linewidth=0.7))
            placed.append((ang[j], r))


def _scheme_line(class_order):
    return (f"Hintiryan et al. 2016 / Harris et al. 2019 classification "
            f"({len(class_order)} classes, 62 sources; n sources in parentheses)")


def plot_grid(point, lo, hi, sig, class_order, nsrc, axis):
    ang = _angles(len(class_order))
    fig, axes = plt.subplots(2, 3, figsize=(15.6, 12.6), subplot_kw={"projection": "polar"})
    for i, (ax, (_, label, color)) in enumerate(zip(axes.ravel(), SUBTYPES)):
        _setup_polar(ax, axis, class_order, nsrc, show_rticklabels=(i == 0))
        r = axis.r(point[i])
        rc, ac = _closed(r, ang)
        lc_, _ = _closed(axis.r(lo[i]), ang)
        hc_, _ = _closed(axis.r(hi[i]), ang)
        ax.fill_between(ac, lc_, hc_, color=color, alpha=0.18, zorder=3)   # 95% mouse CI
        ax.plot(ac, rc, color=color, lw=2.0, zorder=5)
        s = sig[i]
        ax.scatter(ang[s], r[s], color=color, s=26, zorder=6,
                   edgecolor="white", linewidth=0.6)
        ax.scatter(ang[~s], r[~s], facecolor="white", edgecolor=color, s=20,
                   zorder=6, linewidth=1.0)
        _annotate_offscale(ax, axis, ang, point[i], color)
        ax.set_title(label, fontsize=11.5, pad=22, fontweight="bold", color=color)
    fig.suptitle("DA subtype alignment with corticostriatal source classes",
                 fontsize=15.5, fontweight="bold", y=0.984)
    fig.text(0.5, 0.960, _scheme_line(class_order), ha="center", fontsize=10,
             color=ACCENT, fontweight="bold")
    fig.text(0.5, 0.941, axis.blurb, ha="center", fontsize=9, color="#444",
             fontweight="bold")
    fig.text(0.5, 0.924, "fold vs 6-subtype mean; shaded band = 95% CI across 100 "
             "mouse-resampled GAM refits (between-animal, DA side), uncorrected",
             ha="center", fontsize=8.8, color="#666")
    handles = [
        Line2D([0], [0], marker="o", linestyle="none", markerfacecolor="#555",
               markeredgecolor="white", markersize=8, label="two-sided FDR q < 0.05"),
        Line2D([0], [0], marker="o", linestyle="none", markerfacecolor="white",
               markeredgecolor="#555", markeredgewidth=1.3, markersize=8,
               label="not significant"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.036), ncol=2,
               frameon=False, prop={"weight": "bold", "size": 9},
               handletextpad=0.4, columnspacing=2.0)
    fig.text(0.5, 0.012, "marker = FDR-corrected across all 78 cells, band = uncorrected "
             "95% interval, so a few cells show a band clear of 1x with an open marker",
             ha="center", fontsize=8, color="#888")
    fig.tight_layout(rect=(0, 0.070, 1, 0.912), h_pad=7.0, w_pad=2.0)
    figio.save_panel(fig, OUT / f"da_cortex_class_radar_grid_{axis.key}-axis", pad=0.1)


def load_frozen():
    df = pd.read_csv(FROZEN / "da_cortex_class_fold.csv", float_precision="round_trip")
    class_order = list(dict.fromkeys(df["source_class"]))
    nsrc = dict(zip(df["source_class"], df["n_sources"].astype(int)))

    def grid(col):
        return (df.pivot(index="LineCond", columns="source_class", values=col)
                  .loc[[s[0] for s in SUBTYPES], class_order].to_numpy())
    return (grid("fold").astype(float), grid("ci_lo").astype(float), grid("ci_hi").astype(float),
            grid("significant").astype(bool), class_order, nsrc)


def main():
    family = "Helvetica" if figio.ensure_helvetica() else "Arial"
    mpl.rcParams.update({"font.family": family,
                         "font.sans-serif": [family, "Arial", "Helvetica", "DejaVu Sans"],
                         "font.size": 8, "pdf.fonttype": 42, "ps.fonttype": 42})
    point, lo, hi, sig, class_order, nsrc = load_frozen()
    plot_grid(point, lo, hi, sig, class_order, nsrc, PIECEWISE_AXIS)


if __name__ == "__main__":
    main()
