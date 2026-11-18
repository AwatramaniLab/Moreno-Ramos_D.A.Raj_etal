"""DA -> SPN -> cortex cartoon from the tables in frozen/."""

import sys
from pathlib import Path

FIG = Path(__file__).resolve().parents[1]
PKG = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PKG / "common"))
sys.path.insert(0, str(FIG / "code"))

import re

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

import figio
from cartoon_common import *

FROZEN = FIG / "frozen"
OUT = FIG / "output"


def round_dot(ax, cx, cy, wd, **kw):
    """Draw an aspect-corrected circle (the axes are wider than tall)."""
    ax.add_patch(mpatches.Ellipse((cx, cy), width=wd, height=wd * ASPECT, **kw))


def display_da(da):
    """All five are marker-positive populations; show a uniform '+' suffix."""
    return da if da.endswith("+") else da + "+"


def lighten(hex_color, amount):
    c = np.array(mpl.colors.to_rgb(hex_color))
    return tuple(c + (1.0 - c) * amount)


def msn_class(name):
    m = re.search(r"(D[12])_(Sema5a(?:Neg|Pos))", str(name))
    return f"{m.group(1)}_{m.group(2)}" if m else "D1_Sema5aNeg"


def subregion(source):
    return source.split("-")[0]


def pct_label(frac):
    pct = 100.0 * frac
    return f"{pct:.1f}%" if 0.0 < pct < 1.0 else f"{pct:.0f}%"


def _log_cluster_boundary(values):
    s = np.sort(np.asarray(values, dtype=float))
    s = s[s > 0]
    if len(s) < 3:
        return 0.0
    vals = np.log(s)
    best_split, best_sse = 1, np.inf
    for split in range(1, len(vals)):
        low, high = vals[:split], vals[split:]
        sse = float(((low - low.mean()) ** 2).sum() + ((high - high.mean()) ** 2).sum())
        if sse < best_sse:
            best_split, best_sse = split, sse
    return float(np.exp((vals[best_split - 1] + vals[best_split]) / 2.0))


def significant_family_share_boundary(boot):
    """Natural break between low-mass tail and main significant family calls."""
    return _log_cluster_boundary(boot.loc[boot["significant"] & (boot["share"] > 0), "share"])


def _family_badges(fam, msn, reps, rep_pi, rep_fi):
    if not msn:
        return []
    vals = [n["assoc"].get(fam, 0.0) for n in msn]
    top = int(np.argmax(vals))
    badged = {top}
    fj, ti = rep_fi.get(fam), rep_pi.get(msn[top]["pop"])
    if fj is not None and ti is not None:
        for k, n in enumerate(msn):
            pk = rep_pi.get(n["pop"])
            if k == top or pk is None:
                continue
            diff = reps[:, ti, fj] - reps[:, pk, fj]
            if np.percentile(diff, 2.5) <= 0.0:
                badged.add(k)
    return sorted(b + 1 for b in badged)


def build_content():
    enr = pd.read_csv(FROZEN / "da_msn_enrichment_bootstrap.csv")
    dasrc = pd.read_csv(FROZEN / "da_to_source_matrix.csv", index_col=0).reindex(DA_ORDER)
    dasrc = dasrc.div(dasrc.sum(axis=1), axis=0)                  # P(source|DA), direct overlap
    mapping = pd.read_csv(FROZEN / "cortical_source_family_mapping.csv")
    src2mac = dict(zip(mapping.cortical_source, mapping.cortical_macrogroup))
    macro = pd.read_csv(FROZEN / "da_to_macro_matrix.csv",
                        index_col=0).reindex(DA_ORDER)
    macro = macro.div(macro.sum(axis=1), axis=0)[ALL_FAMILIES]
    boot = pd.read_csv(FROZEN / "da_cortex_enrichment_bootstrap.csv")
    sig = {(r.DA, r.family): bool(r.fold > 1.0 and r.q_fdr < 0.05) for r in boot.itertuples(index=False)}
    trend = {(r.DA, r.family): bool(r.fold > 1.0 and 0.05 <= r.q_fdr < 0.10)
             for r in boot.itertuples(index=False)}
    fold_of = {(r.DA, r.family): float(r.fold) for r in boot.itertuples(index=False)}
    sig_share_boundary = significant_family_share_boundary(boot)
    mc = pd.read_csv(FROZEN / "msn_to_cortex_matrix_P_cortex_given_MSN.csv",
                     index_col=0)
    pf_msn = mc.T.groupby(src2mac).sum().T
    pf_msn = pf_msn.div(pf_msn.sum(axis=1), axis=0)
    reps_npz = np.load(FROZEN / "msn_cortex_family_bootstrap_reps.npz", allow_pickle=True)
    reps = reps_npz["boot"]                                     # (N_BOOT, pop, family)
    rep_pi = {p: i for i, p in enumerate(reps_npz["pops"].tolist())}
    rep_fi = {f: i for i, f in enumerate(reps_npz["families"].tolist())}

    content = {}
    for da in DA_ORDER:
        shares = macro.loc[da]
        sig_fams = {f for f in ALL_FAMILIES
                    if sig.get((da, f), False) and shares[f] >= sig_share_boundary}
        trend_fams = {f for f in ALL_FAMILIES
                      if trend.get((da, f), False) and shares[f] >= sig_share_boundary}
        ns_fams = set()
        chosen = sig_fams | trend_fams
        if not chosen:
            elig = [f for f in ALL_FAMILIES
                    if fold_of.get((da, f), 0.0) > 1.0 and shares[f] >= sig_share_boundary]
            if elig:
                ns_fams = {max(elig, key=lambda f: fold_of[(da, f)])}
                chosen = ns_fams
        fam_names = sorted(chosen, key=lambda f: -shares[f])
        chosen_msn = enr[(enr.DA == da) & enr["significant"]].sort_values("fold", ascending=False)
        top_msn = []
        for r in chosen_msn.itertuples(index=False):
            w = pf_msn.loc[r.MSN_population, fam_names].to_dict()   # raw P(family|MSN)
            top_msn.append({"label": short_msn(r.MSN_population), "pop": r.MSN_population,
                            "cls": msn_class(r.MSN_population), "assoc": w})
        fams = []
        for fam in fam_names:
            srcs = [s for s in dasrc.columns if src2mac.get(s) == fam]
            comp = dasrc.loc[da, srcs].groupby(subregion).sum().sort_values(ascending=False)
            comp = comp / comp.sum()
            segs = [(k, float(v)) for k, v in comp.head(N_SUBREGION).items()]
            other = float(1.0 - sum(v for _, v in segs))
            if other > 0.02:
                segs.append(("other", other))
            badges = _family_badges(fam, top_msn, reps, rep_pi, rep_fi)
            fams.append({"family": fam, "share": float(macro.loc[da, fam]), "segs": segs,
                         "badges": badges, "enriched": fam in sig_fams,
                         "trend": fam in trend_fams, "ns": fam in ns_fams})
        content[da] = {"msn": top_msn, "fams": fams}
    return content


def badge(ax, x, y, n, color, r=0.0110, fs=7.0):
    round_dot(ax, x, y, r, facecolor=color, edgecolor="white", linewidth=1.0, zorder=7)
    txt = str(n)
    ax.text(x, y, txt, ha="center", va="center", color="white",
            fontsize=fs * (0.78 if len(txt) > 1 else 1.0),
            fontweight="bold", zorder=8)


def draw_family_block(ax, x0, y, block, badge_right, renderer, w=W_FAM):
    fam = block["family"]
    color = MACRO_COLORS[fam]
    ax.add_patch(mpatches.FancyBboxPatch((x0, y + 0.020), w, 0.040,
                 boxstyle="round,pad=0.002,rounding_size=0.010",
                 facecolor=color, edgecolor="none", zorder=4))
    if block.get("enriched"):
        ax.scatter([x0 + w - 0.012], [y + 0.052], marker="*", s=34, c="#ffd23f",
                   edgecolor="#6b5200", linewidths=0.4, zorder=6)
    elif block.get("trend"):
        ax.scatter([x0 + w - 0.012], [y + 0.052], marker="*", s=28, facecolor="none",
                   edgecolor="#e8b800", linewidths=0.9, zorder=6)
    elif block.get("ns"):
        ax.text(x0 + w - 0.010, y + 0.052, "n.s.", ha="right", va="center",
                fontsize=4.6, fontstyle="italic", color="white", zorder=6)
    t = ax.text(x0, y + 0.040, f"{FAMILY_ABBR[fam]} {pct_label(block['share'])}",
                va="center", color="white", fontsize=7.0, fontweight="bold", zorder=5)
    inv = ax.transData.inverted()
    bb = t.get_window_extent(renderer)
    name_w = inv.transform((bb.x1, 0))[0] - inv.transform((bb.x0, 0))[0]
    clear_x = max(x0 + 0.032, badge_right + 0.006)
    if (x0 + w / 2) - name_w / 2 > clear_x:
        t.set_ha("center"); t.set_position((x0 + w / 2, y + 0.040))
    else:
        t.set_ha("left"); t.set_position((badge_right + 0.008, y + 0.040))
    seg_colors = []
    bx, bh, by = x0, 0.018, y - 0.004
    for i, (name, frac) in enumerate(block["segs"]):
        col = "#d9dde0" if name == "other" else lighten(color, 0.18 + 0.20 * i)
        seg_colors.append(col)
        ax.add_patch(mpatches.Rectangle((bx, by), w * frac, bh, facecolor=col,
                     edgecolor="white", linewidth=0.7, zorder=4))
        bx += w * frac
    ly = y - 0.030
    for (name, frac), col in zip(block["segs"], seg_colors):
        if name == "other":
            continue
        ax.add_patch(mpatches.Rectangle((x0, ly - 0.006), 0.011, 0.012, facecolor=col,
                     edgecolor="#999999", linewidth=0.4, zorder=4))
        ax.text(x0 + 0.016, ly, f"{name}  {frac*100:.0f}%", ha="left", va="center",
                fontsize=7.2, color="#333333", zorder=5)
        ly -= 0.017
    return w


def msn_node_layout(k, yc):
    """(x, node_y, label_y, label_va) per SPN node, centred at row y=yc."""
    def spread(m):
        if m <= 1:
            return [0.245]
        if m == 2:
            return [0.205, 0.285]
        lo, hi = 0.181, 0.309
        return [lo + (hi - lo) * i / (m - 1) for i in range(m)]
    if k <= 3:
        return [(x, yc, yc - 0.040, "top") for x in spread(k)]
    if k <= 8:                                               # 2 rows: labels above / below
        nt = (k + 1) // 2
        return ([(x, yc + 0.019, yc + 0.048, "bottom") for x in spread(nt)]
                + [(x, yc - 0.021, yc - 0.040, "top") for x in spread(k - nt)])
    per = (k + 2) // 3
    rows_y = [yc + 0.062, yc, yc - 0.066]
    rows_ly = [yc + 0.090, yc - 0.019, yc - 0.085]
    rows_va = ["bottom", "top", "top"]
    out, i = [], 0
    for ri in range(3):
        row = list(range(i, min(i + per, k)))
        for x in spread(len(row)):
            out.append((x, rows_y[ri], rows_ly[ri], rows_va[ri]))
        i += per
    return out


def draw_one_family(ax, fx, suby, block, msn, renderer):
    """One cortical-family block plus its SPN badge(s) at (fx, suby)."""
    nums = block["badges"]
    cy = suby + 0.040
    n = len(nums)
    if n <= 3:                 # single row, full-size badges
        step = 0.013 if n <= 2 else 0.011
        x0b = fx + 0.020 if n == 1 else fx + 0.020 - step * (n - 1) / 2
        pos, r, fs = [(x0b + step * i, cy) for i in range(n)], 0.0110, 7.0
    else:
        ncol = (n + 1) // 2
        step, r, fs = 0.0116, 0.0082, 5.2
        x0b = fx + 0.015
        pos = [(x0b + step * (i % ncol), cy + (0.0094 if i < ncol else -0.0094)) for i in range(n)]
    badge_right = max(p[0] for p in pos) + 0.0055
    draw_family_block(ax, fx, suby, block, badge_right, renderer)
    for (bx, by), num in zip(pos, nums):
        badge(ax, bx, by, num, SUBTYPE_COLORS[msn[num - 1]["cls"]], r=r, fs=fs)


def draw_legend_area(ax, x0, y0, example):
    w, h = 2 * W_FAM + FAM_GAP, 0.300
    ax.add_patch(mpatches.FancyBboxPatch(
        (x0, y0), w, h, boxstyle="round,pad=0.004,rounding_size=0.010",
        facecolor="#fbfbfb", edgecolor="#c7cdd3", linewidth=0.8, zorder=3))

    def ltext(x, y, s, size=6.5, weight="normal", color="#3f3f3f",
              ha="left", va="center", z=6):
        return ax.text(x, y, s, fontsize=size, fontweight=weight, color=color,
                       ha=ha, va=va, zorder=z, linespacing=1.3)

    xm = x0 + 0.150
    ax.plot([xm, xm], [y0 + 0.015, y0 + h - 0.015], color="#cbd1d6", linewidth=0.8, zorder=4)
    top_y = y0 + h - 0.024

    lx = x0 + 0.012
    ltext(lx, top_y, "SPN node", size=7.5, weight="bold", color="#222222")
    node_x, node_y = x0 + 0.078, y0 + 0.205
    ax.add_patch(mpatches.Circle((node_x, node_y), 0.0135, facecolor=SUBTYPE_COLORS["D1_Sema5aNeg"],
                 edgecolor="white", linewidth=1.0, zorder=5))
    badge(ax, node_x + 0.012, node_y + 0.011, 1, SUBTYPE_COLORS["D1_Sema5aNeg"])
    ax.plot([node_x - 0.015, node_x - 0.030], [node_y, node_y], color="#9aa0a6", linewidth=0.7, zorder=5)
    ltext(node_x - 0.033, node_y, "fill =\nclass", ha="right")
    ax.plot([node_x + 0.021, node_x + 0.032], [node_y + 0.017, node_y + 0.026], color="#9aa0a6", linewidth=0.7, zorder=5)
    ltext(node_x + 0.034, node_y + 0.030, "# = rank")
    label_y = node_y - 0.032
    ltext(node_x, label_y, "D1 Gaba 7", size=SPN_LABEL_FS, weight="bold", color="#222222", ha="center")
    bracket_y = label_y - 0.014
    ax.plot([node_x - 0.030, node_x + 0.030], [bracket_y, bracket_y], color="#9aa0a6", linewidth=0.7, zorder=5)
    for bx in (node_x - 0.030, node_x + 0.030):
        ax.plot([bx, bx], [bracket_y, bracket_y + 0.005], color="#9aa0a6", linewidth=0.7, zorder=5)
    ltext(node_x, bracket_y - 0.011, "subtype label", size=6.0, ha="center")

    for i, (lab, cls) in enumerate([("D1 Gaba", "D1_Sema5aNeg"), ("D1 Sema5a Gaba", "D1_Sema5aPos"),
                                    ("D2 Gaba", "D2_Sema5aNeg")]):
        cy = y0 + 0.108 - 0.021 * i
        ax.add_patch(mpatches.Circle((lx + 0.007, cy), 0.0070, facecolor=SUBTYPE_COLORS[cls],
                     edgecolor="white", linewidth=0.7, zorder=5))
        ltext(lx + 0.018, cy, lab)
    ltext(lx, y0 + 0.030, "#, * = location pattern\n(Ext. Data Fig. 13)", size=6.0, color="#6f757a")

    rx = xm + 0.012
    ltext(rx, top_y, "Cortical family", size=7.5, weight="bold", color="#222222")
    ky = y0 + h - 0.054
    ax.scatter([rx + 0.004], [ky], marker="*", s=34, c="#ffd23f", edgecolor="#6b5200", linewidths=0.4, zorder=7)
    ltext(rx + 0.011, ky, "q<.05", size=6.0, color="#6f757a")
    ax.scatter([rx + 0.050], [ky], marker="*", s=30, facecolor="none", edgecolor="#e8b800", linewidths=0.8, zorder=7)
    ltext(rx + 0.057, ky, "q<.10", size=6.0, color="#6f757a")
    ax.text(rx + 0.096, ky, "n.s.", fontsize=6.0, fontstyle="italic", color="#6f757a", ha="left", va="center", zorder=7)
    ltext(rx + 0.110, ky, "not sig.", size=6.0, color="#6f757a")
    pill_x, pill_y, pill_w, pill_h = rx, y0 + 0.180, 0.140, 0.032
    ax.add_patch(mpatches.FancyBboxPatch((pill_x, pill_y), pill_w, pill_h,
                 boxstyle="round,pad=0.002,rounding_size=0.008",
                 facecolor=MACRO_COLORS["Limb/trunk motor"], edgecolor="none", zorder=5))
    badge(ax, pill_x + 0.014, pill_y + pill_h / 2, 1, SUBTYPE_COLORS["D1_Sema5aNeg"])
    badge(ax, pill_x + 0.030, pill_y + pill_h / 2, 2, SUBTYPE_COLORS["D1_Sema5aPos"])
    ax.text(pill_x + 0.050, pill_y + pill_h / 2, "Family 12%", fontsize=7.0, color="white",
                 ha="left", va="center", zorder=6, fontweight="bold")
    ax.scatter([pill_x + pill_w - 0.011], [pill_y + pill_h - 0.007], marker="*", s=30,
               c="#ffd23f", edgecolor="#6b5200", linewidths=0.4, zorder=7)
    ltext(rx, y0 + 0.141, "pill % = summed voxel overlap of this DA's\nstriatal territory with every cortical\nsource; fraction from the family's sources\n(not literal input onto DA neurons)", size=6.0)
    bar_x, bar_y, bar_w, bar_h = rx, y0 + 0.098, 0.140, 0.012
    segs = [0.48, 0.27, 0.17, 0.08]
    bx = bar_x
    for i, frac in enumerate(segs):
        col = "#d9dde0" if i == len(segs) - 1 else lighten(MACRO_COLORS["Limb/trunk motor"], 0.18 + 0.20 * i)
        ax.add_patch(mpatches.Rectangle((bx, bar_y), bar_w * frac, bar_h,
                     facecolor=col, edgecolor="white", linewidth=0.5, zorder=5))
        bx += bar_w * frac
    ltext(rx, y0 + 0.067, f"subregion % = split of the family's overlap,\ne.g. {example}\ngray = other >2%", size=6.0)
    ltext(rx, y0 + 0.022, "circled # = SPNs with greatest\nfamily share", size=6.0)


def draw(content):
    global ASPECT
    fig, ax = plt.subplots(figsize=(13.5, 10.5))

    layout, anchor = [], FAM_TOP_ANCHOR
    for da in DA_ORDER:
        fams = content[da]["fams"]
        subrows = [fams[i:i + MAX_PER_SUBROW] for i in range(0, len(fams), MAX_PER_SUBROW)]
        if len(content[da]["msn"]) > 8 and len(subrows) == 1:
            subrows.append([])
        subys = [anchor - i * SUBROW_H for i in range(len(subrows))]
        layout.append((da, subrows, subys, (subys[0] + subys[-1]) / 2.0))
        anchor = subys[-1] - SUBROW_H
    top_anchor, bot_anchor = layout[0][2][0], layout[-1][2][-1]
    hdr_div_y, hdr_txt_y = top_anchor + 0.090, top_anchor + 0.112

    xL, xR = 0.010, X_BAND_R
    yB, yT = bot_anchor - 0.100, hdr_txt_y + 0.024
    ax.set_xlim(xL, xR)
    ax.set_ylim(yB, yT)
    ax.axis("off")
    pos = ax.get_position()
    ASPECT = (pos.width * 13.5 * (yT - yB)) / (pos.height * 10.5 * (xR - xL))  # round badges
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()

    for x, t in [(0.073, "DA population"), (0.245, "Enriched SPN targets"),
                 (0.625, "Cortical input families (share, by subregion)")]:
        ax.text(x, hdr_txt_y, t, ha="center", fontsize=11.5, fontweight="bold", color="#1a1a1a")
    ax.plot([0.02, X_BAND_R], [hdr_div_y, hdr_div_y], color="#c7ccd1", linewidth=1.1, zorder=1)

    for da, subrows, subys, row_center in layout:
        color = DA_COLORS[da]
        msn = content[da]["msn"]
        ax.add_patch(mpatches.Rectangle((0.01, subys[-1] - 0.088), X_BAND_R - 0.01,
                     (subys[0] + 0.078) - (subys[-1] - 0.088),
                     facecolor=lighten(color, 0.93), edgecolor="none", zorder=0))
        ax.add_patch(mpatches.FancyBboxPatch((0.02, row_center - 0.030), 0.105, 0.060,
                     boxstyle="round,pad=0.003,rounding_size=0.012",
                     facecolor=color, edgecolor="none", zorder=4))
        ax.text(0.0725, row_center, display_da(da), ha="center", va="center", color="white",
                    fontsize=9.8, fontweight="bold", zorder=5)
        ax.annotate("", xy=(0.164, row_center), xytext=(0.130, row_center),
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=1.8, shrinkA=0, shrinkB=0), zorder=3)

        node_layout = msn_node_layout(len(msn), row_center)
        ax.annotate("", xy=(0.327, row_center), xytext=(0.378, row_center),
                    arrowprops=dict(arrowstyle="-|>", color="#a8adb2", lw=1.3,
                                    shrinkA=0, shrinkB=0), zorder=2)
        if da == DA_ORDER[0]:
            ax.text(0.147, row_center + 0.014, "projects to", ha="center", va="bottom",
                    fontsize=5.6, fontstyle="italic", color="#8a8f94", zorder=6)
            ax.text(0.3525, row_center + 0.014, "innervated by", ha="center", va="bottom",
                    fontsize=5.6, fontstyle="italic", color="#8a8f94", zorder=6)
        fs = SPN_LABEL_FS
        for n, (node, (x, ny, ly, va)) in enumerate(zip(msn, node_layout), start=1):
            ax.add_patch(mpatches.Circle((x, ny), 0.0135, facecolor=SUBTYPE_COLORS[node["cls"]],
                         edgecolor="white", linewidth=1.0, zorder=5))
            ax.text(x, ly, node["label"].replace("Sema5a Gaba", "Sema5a\nGaba"), ha="center", va=va, fontsize=fs,
                    fontweight="bold", color="#222222", zorder=6)
            badge(ax, x + 0.012, ny + 0.011, n, SUBTYPE_COLORS[node["cls"]])
        for suby, row in zip(subys, subrows):
            fx = X_FAM0
            for block in row:
                draw_one_family(ax, fx, suby, block, msn, renderer)
                fx += W_FAM + FAM_GAP
    som = next(f for f in content["Sox6"]["fams"] if f["family"] == "Somatosensory cortex")
    (a, fa), (b, fb) = som["segs"][:2]
    example = f"{fa:.0%} of somatosensory overlap in\nSox6+ territory from {a}, {fb:.0%} from {b};"
    draw_legend_area(ax, X_FAM0 + (W_FAM + FAM_GAP), bot_anchor - 0.065, example)
    return fig


def main():
    content = build_content()
    fam = "Helvetica" if figio.ensure_helvetica() else "Arial"
    mpl.rcParams.update({"font.family": fam, "font.sans-serif": [fam, "Arial", "DejaVu Sans"],
                         "pdf.fonttype": 42, "ps.fonttype": 42})
    figio.save_panel(draw(content), OUT / "msn_target_cartoon", pad=0.08)


if __name__ == "__main__":
    main()
