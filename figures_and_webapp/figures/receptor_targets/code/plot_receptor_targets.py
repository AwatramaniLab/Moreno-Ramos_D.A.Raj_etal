"""Receptor dotplot from frozen/receptor_z.csv, receptor_pct.csv and figure_columns.csv."""
import textwrap
from pathlib import Path

import numpy as np, pandas as pd
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.cm as cm
import matplotlib.font_manager as fm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
np.random.seed(0)

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parent / "frozen"
OUT = HERE.parent / "output"


def _register_helvetica():
    src = Path("/System/Library/Fonts/Helvetica.ttc")
    if not src.exists():
        return
    try:
        from fontTools.ttLib import TTCollection
    except ImportError:
        return
    cache = HERE / "fonts"; cache.mkdir(exist_ok=True); coll = None
    for sub, fn in {"Regular": "Helvetica-Regular.ttf", "Bold": "Helvetica-Bold.ttf"}.items():
        out = cache / fn
        if not out.exists():
            coll = coll or TTCollection(str(src))
            for f in coll.fonts:
                if f["name"].getDebugName(2) == sub:
                    f.save(str(out)); break
        if out.exists():
            fm.fontManager.addfont(str(out))


_register_helvetica()
mpl.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Helvetica", "DejaVu Sans"],
                     "mathtext.default": "regular", "pdf.fonttype": 42, "ps.fonttype": 42})
ANN = pd.read_csv(FROZEN / "receptor_annotation.csv")
CW = pd.read_csv(FROZEN / "subtype_crosswalk.csv")
CLUSTER2NAME = dict(zip(CW["cluster"], CW["subtype"]))
SUBCOLOR = dict(zip(CW["subtype"], CW["color"]))
ORDER = list(CW["subtype"])
TIER_COLOR = {"APPROVED": "#c0392b", "LIGAND": "#e08a1e", "ORPHAN": "#8a8f96"}
FAM_COLOR = {"Sox6": "#1f3a93", "Calb1": "#e67e22", "Gad2": "#2e8b57"}

CALB1 = ((((18, 14), 5), (12, (6, 11))), ((19, (13, 9)), 7))
SOX6 = (((2, (8, 10)), 4), (3, 1))
TOPO = (CALB1, (SOX6, (15, 20)))


def _depth(node): return 0 if isinstance(node, int) else 1 + max(_depth(c) for c in node)


def _draw(ax, node, row_y, xu, x_leaf):
    if isinstance(node, int):
        y = row_y[CLUSTER2NAME[node]]
        return x_leaf, y, 0
    kids = [_draw(ax, c, row_y, xu, x_leaf) for c in node]
    depth = 1 + max(k[2] for k in kids)
    nx = x_leaf - depth * xu; ys = [k[1] for k in kids]
    ax.plot([nx, nx], [min(ys), max(ys)], color="#333", lw=2.0)
    for kx, ky, _ in kids:
        ax.plot([nx, kx], [ky, ky], color="#333", lw=2.0)
    return nx, (min(ys) + max(ys)) / 2, depth


def marker_mt(s): return s.replace("+", "$^{+}$").replace("-", "$^{-}$")


def wrap_marker(s):
    toks = s.split("/")
    if len(toks) <= 2:
        return marker_mt(s)
    lines = ["/".join(toks[k:k + 2]) + ("/" if k + 2 < len(toks) else "") for k in range(0, len(toks), 2)]
    return marker_mt("\n".join(lines))


def fam_of(s): return s.split(":")[0]


def save_out(fig, stem):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{stem}.png", dpi=600, bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.ai", format="pdf", bbox_inches="tight")
    plt.close(fig)


def render(pct, z, cols):
    n = len(ORDER); row_y = {s: n - 1 - i for i, s in enumerate(ORDER)}
    top = max(row_y.values()) + 0.5
    tier_of = dict(zip(ANN.gene, ANN.tier))
    ncol = len(cols)
    cmap = plt.cm.RdBu_r
    colw = 0.62
    DENW, ANNW, SPW, matw, LEGW = 4.8, 15.2, 0.42, ncol * colw, 4.7
    fig = plt.figure(figsize=(DENW + ANNW + SPW + matw + LEGW, 1.12 * n + 4.2))
    gs = fig.add_gridspec(1, 5, width_ratios=[DENW, ANNW, SPW, matw, LEGW], wspace=0.0)
    axd, axa, axsp, axm, axl = [fig.add_subplot(gs[i]) for i in range(5)]
    for ax in (axd, axa, axsp, axm, axl):
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
        ax.patch.set_visible(False)
        ax.set_ylim(-0.7, n + 0.9)
    axl.set_xlim(0, 1); axsp.set_xlim(0, 1)
    fam_rows = {}
    for s in ORDER: fam_rows.setdefault(fam_of(s), []).append(row_y[s])

    def draw_bg(ax, x0, x1, rows_sep, ztop=3, line_x0=None):
        lx0 = x0 if line_x0 is None else line_x0
        for fam, ys in fam_rows.items():
            y0, y1 = min(ys) - 0.5, max(ys) + 0.5
            ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, color=FAM_COLOR[fam], alpha=0.17, lw=0, zorder=0, clip_on=False))
            ax.plot([lx0, x1], [y0, y0], color="#111", lw=1.4, clip_on=False, zorder=ztop, solid_capstyle="butt")
        ax.plot([lx0, x1], [top, top], color="#111", lw=1.9, clip_on=False, zorder=ztop, solid_capstyle="butt")   # top border
        if rows_sep:
            for i in range(n - 1):
                ax.plot([lx0, x1], [i + 0.5, i + 0.5], color="#d5d5d5", lw=0.5, clip_on=False, zorder=0.4, solid_capstyle="butt")

    XL, XLEAF, BARW = -2.45, 0.0, 0.5
    axd.set_xlim(XL, 0.17)
    draw_bg(axd, XL, 0.17, rows_sep=False)
    for fam, ys in fam_rows.items():
        y0, y1 = min(ys) - 0.5, max(ys) + 0.5
        axd.add_patch(Rectangle((XL, y0), BARW, y1 - y0, color=FAM_COLOR[fam], lw=0, zorder=2, clip_on=False))
        axd.text(XL + BARW / 2, np.mean(ys), marker_mt(fam + "+"), fontsize=31, fontweight="bold", color="white",
                 va="center", ha="center", rotation=90, clip_on=False, zorder=3)
    _draw(axd, TOPO, row_y, 1.45 / _depth(TOPO), XLEAF)
    for s in ORDER:
        axd.scatter([XLEAF], [row_y[s]], s=560, c=SUBCOLOR[s], edgecolors="#333", linewidths=1.2, zorder=5, clip_on=False)
    axd.text(XL, top + 0.40, "Family", fontsize=28, fontweight="bold", color="#111", va="bottom", ha="left")

    axa.set_xlim(0, 1)
    draw_bg(axa, 0.0, 1.0, rows_sep=True)
    COLX = dict(num=0.012, name=0.052, marker=0.30, origin=0.55, proj=0.765)
    hy = top + 0.40
    for key, lab in [("num", "Subtype"), ("marker", "Marker(s)"), ("origin", "Origin"), ("proj", "Projection")]:
        axa.text(COLX[key], hy, lab, fontsize=28, fontweight="bold", va="bottom", ha="left")
    cwm = CW.set_index("subtype")
    for s in ORDER:
        y = row_y[s]; r = cwm.loc[s]
        axa.text(COLX["num"], y, f"{int(r['cluster'])}", fontsize=21, va="center")
        axa.text(COLX["name"], y, s, fontsize=21, va="center", fontstyle="italic", fontweight="bold")
        axa.text(COLX["marker"], y, wrap_marker(r["marker"]), fontsize=21, va="center", linespacing=1.2)
        axa.text(COLX["origin"], y, textwrap.fill(r["origin"], 16), fontsize=21, va="center", linespacing=1.1)
        axa.text(COLX["proj"], y, textwrap.fill(r["projection"], 20), fontsize=20, va="center", linespacing=1.12)

    draw_bg(axsp, 0.0, 1.0, rows_sep=True, ztop=6)

    mx1 = ncol - 0.5 + 0.45
    axm.set_xlim(-0.5, mx1)
    draw_bg(axm, -0.5, mx1, rows_sep=True, ztop=6)
    norm = mpl.colors.Normalize(-2.5, 2.5)
    for j, g in enumerate(cols):
        for s in ORDER:
            p = pct.loc[s, g]
            if p <= 0: continue
            axm.scatter([j], [row_y[s]], s=140 + 950 * p, color=cmap(norm(np.clip(z.loc[s, g], -2.5, 2.5))),
                        edgecolors="#999", linewidths=0.6, zorder=3)
    for j, g in enumerate(cols):
        axm.text(j - 0.1, top + 0.12, g, rotation=45, ha="left", va="bottom", rotation_mode="anchor",
                 fontsize=20, color=TIER_COLOR[tier_of.get(g, "ORPHAN")], clip_on=False, zorder=7)

    sm = cm.ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
    cax = axl.inset_axes([0.16, 0.58, 0.13, 0.32])
    cb = fig.colorbar(sm, cax=cax); cb.set_label("scaled expression (z)", fontsize=22); cb.ax.tick_params(labelsize=18)
    tier_h = [Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=21,
              label={"APPROVED": "Approved drug", "LIGAND": "Has ligand", "ORPHAN": "Orphan"}[t])
              for t, c in TIER_COLOR.items()]
    axl.add_artist(axl.legend(handles=tier_h, loc="upper left", bbox_to_anchor=(0.05, 0.46), fontsize=21,
                              frameon=False, title="Gene label = approval", title_fontsize=22))
    size_h = [Line2D([0], [0], marker="o", color="w", markerfacecolor="#777",
              markersize=np.sqrt(140 + 950 * p) * 0.9, label=f"{int(p*100)}%") for p in (0.1, 0.4, 0.8)]
    axl.legend(handles=size_h, loc="upper left", bbox_to_anchor=(0.05, 0.20), fontsize=21,
               frameon=False, title="% cells detected", title_fontsize=22, labelspacing=2.2, handletextpad=1.3)

    save_out(fig, "fig_druggable_targets_oscar_dotplot")


if __name__ == "__main__":
    z = pd.read_csv(FROZEN / "receptor_z.csv", index_col=0)
    pct = pd.read_csv(FROZEN / "receptor_pct.csv", index_col=0)
    cols = list(pd.read_csv(FROZEN / "figure_columns.csv")["gene"])
    render(pct, z, cols)
