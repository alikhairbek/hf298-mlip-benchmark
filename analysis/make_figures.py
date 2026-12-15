#!/usr/bin/env python3
"""Figures of the paper (benchmark v1.2).  Plain matplotlib; PNG (600 dpi) and PDF in analysis/output/figures/.

u95 is the 95 % uncertainty, twice the root-mean-square deviation from the reference values; intervals are 95 % bootstrap intervals.
Every method keeps one colour and one marker shape in all figures; open markers are the smaller or 'e' member of a model pair.
"""
import sys; from pathlib import Path as _P; sys.path.insert(0, str(_P(__file__).resolve().parent))
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
from core import *

FIG = OUT / "figures"; FIG.mkdir(exist_ok=True, parents=True)
AFTER_SAVE = None                                  # optional hook (fig, path, width_in) used for layout checks
INK, META, GRIDC = "#222222", "#6B6B6B", "#E3E3E3"
COL = {"uma-m": "#0072B2", "uma-s": "#0072B2", "aimnet2": "#009E73", "mace-off23-medium": "#D55E00", "mace-off23-small": "#D55E00", "egret-1": "#1B8A9E", "egret-1e": "#1B8A9E",
       "ani-1ccx": "#AA4499", "ani-2x": "#B07A00", "xtb-gfn2": "#6B6B6B", "dft": "#222222"}
MK = {"uma-m": "o", "uma-s": "o", "aimnet2": "s", "mace-off23-medium": "^", "mace-off23-small": "^", "egret-1": "D", "egret-1e": "D", "ani-1ccx": "v", "ani-2x": "P", "xtb-gfn2": "X", "dft": "*"}
OPEN = {"uma-s", "mace-off23-small", "egret-1e"}
NAME = dict(LABEL); NAME["dft"] = "ωB97M-V/def2-TZVPD"
SHOWN = ["uma-m", "aimnet2", "mace-off23-medium", "egret-1e", "ani-1ccx", "ani-2x", "xtb-gfn2"]        # UMA-s, MACE-OFF23 small and Egret-1 coincide with their siblings in multi-method panels
UNIT = "kcal mol$^{-1}$"

def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "axes.titleweight": "regular", "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8, "axes.edgecolor": INK,
                         "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK, "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
                         "savefig.dpi": 600, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42, "figure.dpi": 110, "lines.linewidth": 1.2})
def mstyle(m, ms=5.2, **kw):
    d = dict(marker=MK[m], ms=ms * (1.35 if MK[m] == "*" else 1.0), mec=COL[m], mfc=("white" if m in OPEN else COL[m]), mew=1.2, color=COL[m], ls="none"); d.update(kw); return d
def letter(ax, s, dx=-0.16, dy=1.03): ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")
def logticks(ax, vals, axis="x"):
    a = ax.xaxis if axis == "x" else ax.yaxis; a.set_major_locator(FixedLocator(vals)); a.set_major_formatter(FixedFormatter([f"{v:g}" for v in vals])); a.set_minor_locator(NullLocator())
def save(fig, name, width):
    p = FIG / f"{name}.png"; fig.savefig(p); fig.savefig(FIG / f"{name}.pdf")
    if AFTER_SAVE: AFTER_SAVE(fig, p, width)
    plt.close(fig); print("saved", name)
def ci(e, stat="u95", nboot=2000): return boot_ci(np.asarray(e, float), stat, nboot=nboot)
def u95(e): e = np.asarray(e, float); return 2 * np.sqrt((e ** 2).mean())

def load():
    B = benchmark().set_index("id"); EV = {m: pd.read_csv(EVAL / f"{m}_evaluated.csv").set_index("id") for m in MODELS}
    return B, EV

# ------------------------------------------------------------------------------------------------ Figure 1
def fig1(B, EV):
    H = pd.read_csv(EVAL / "headline.csv").set_index("model"); S = pd.read_csv(EVAL / "summary_long.csv")
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 3.4), gridspec_kw=dict(width_ratios=[1.0, 1.05], wspace=0.42))
    ax = axes[0]; order = [m for m in MODELS]; ys = np.arange(len(order))[::-1]
    for y, m in zip(ys, order):
        r = H.loc[LABEL[m]]
        ax.plot([r.u95_lo, r.u95_hi], [y, y], color=COL[m], lw=1.6, solid_capstyle="round"); ax.plot(r.u95, y, **mstyle(m))
        ax.plot(r.MAD, y, marker="|", ms=9, mew=1.6, color=COL[m], ls="none")
    ax.set_xscale("log"); ax.set_xlim(1.6, 42); logticks(ax, [2, 5, 10, 20, 40]); ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_yticks(ys); ax.set_yticklabels([NAME[m] for m in order]); ax.tick_params(axis="y", length=0, labelsize=8)
    ax.set_xlabel(f"error on {int(H.n.max())} molecules, {UNIT}"); ax.grid(axis="x", color=GRIDC, lw=0.6); ax.set_axisbelow(True)
    ax.legend(handles=[Line2D([], [], marker="o", color=META, ls="-", lw=1.6, ms=5, label="$u_{95}$ = 2 RMSD, with 95 % interval"), Line2D([], [], marker="|", color=META, ls="none", ms=9, mew=1.6, label="mean absolute deviation")],
              loc="upper center", bbox_to_anchor=(0.42, -0.2), ncol=1, handlelength=1.6, borderaxespad=0)
    ax.set_title("Eight potentials lie within\n2 kcal mol$^{-1}$ of each other", pad=8); letter(ax, "a", dx=-0.5)
    ax = axes[1]; tiers = [("tier A+", "ATcT"), ("tier A", "A"), ("tier B", "B"), ("tier C", "C")]; xt = np.arange(4)
    for i, m in enumerate(SHOWN):
        rows = [S[(S.model == m) & (S.subset == t)].iloc[0] for t, _ in tiers]; v = np.array([r.u95 for r in rows]); lo = np.array([r.u95_lo for r in rows]); hi = np.array([r.u95_hi for r in rows])
        off = (i - (len(SHOWN) - 1) / 2) * 0.1
        ax.errorbar(xt + off, v, yerr=[v - lo, hi - v], ecolor=COL[m], elinewidth=1.0, capsize=0, **{k: w for k, w in mstyle(m, ms=4.6).items()}, label=NAME[m])
    nn = [int(S[(S.model == "uma-m") & (S.subset == t)].iloc[0].n) for t, _ in tiers]
    ax.set_yscale("log"); ax.set_ylim(2, 75); logticks(ax, [2, 5, 10, 20, 50], "y"); ax.set_xlim(-0.55, 3.55)
    ax.set_xticks(xt); ax.set_xticklabels([f"{l}\nn = {n}" for (_, l), n in zip(tiers, nn)]); ax.set_xlabel("tier of the reference value"); ax.set_ylabel(f"$u_{{95}}$, {UNIT}")
    ax.grid(axis="y", color=GRIDC, lw=0.6); ax.set_axisbelow(True)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=3, handletextpad=0.2, columnspacing=0.9, borderaxespad=0, fontsize=8)
    ax.set_title("Against ATcT values the best\npotentials reach 3 kcal mol$^{-1}$", pad=8); letter(ax, "b", dx=-0.2)
    save(fig, "fig1_accuracy", 7.0)

# ------------------------------------------------------------------------------------------------ Figure 2
def fig2(B, EV):
    T = pd.read_csv(EVAL / "dft_per_molecule.csv", index_col=0); S2 = pd.read_csv(EVAL / "dft_enthalpy_summary.csv"); BS = pd.read_csv(EVAL / "bond_separation_summary.csv")
    fig = plt.figure(figsize=(6.75, 3.3)); gs = fig.add_gridspec(1, 5, width_ratios=[0.9, 0.5, 0.9, 1.22, 0.85], wspace=0.0, left=0.09, right=0.965, bottom=0.26, top=0.83)
    axes = [fig.add_subplot(gs[0]), fig.add_subplot(gs[2]), fig.add_subplot(gs[4])]      # columns 1 and 3 hold the axis and row labels
    ax = axes[0]; d = T.d_TAEe.values
    ax.hist(d, bins=np.arange(-0.15, 0.4501, 0.025), color=COL["uma-m"], edgecolor="white", lw=0.4)
    ax.axvline(0, color=META, lw=0.8); ax.set_xlim(-0.17, 0.47); ax.set_xlabel(f"atomisation energy,\nUMA-m − functional,\n{UNIT}"); ax.set_ylabel(f"molecules (n = {len(d)})")
    ax.set_title("UMA-m reproduces\nits functional", pad=8); letter(ax, "a", dx=-0.42)
    ax.text(0.98, 0.95, f"RMS {np.sqrt((d ** 2).mean()):.2f}", transform=ax.transAxes, ha="right", va="top", fontsize=8)
    ax = axes[1]; A = T[T.tier == "A+"]
    ax.plot([-14.5, 12.5], [-14.5, 12.5], color=META, lw=0.8, zorder=1)
    ax.plot(A.err_dft_raw, A.err_uma_raw, ls="none", marker="o", ms=3.2, mfc=COL["uma-m"], mec="white", mew=0.3, alpha=0.85, zorder=2)
    lab = {A.err_dft_raw.idxmin(): (3.4, -0.4, "left"), A.err_dft_raw.idxmax(): (-3.4, 1.6, "right")}
    for i, (ox, oy, ha) in lab.items():
        ax.annotate(A.formula[i].replace("C6F6", "C$_6$F$_6$").replace("O3", "O$_3$"), (A.err_dft_raw[i], A.err_uma_raw[i]), xytext=(A.err_dft_raw[i] + ox, A.err_uma_raw[i] + oy), fontsize=8, ha=ha, va="center",
                    arrowprops=dict(arrowstyle="-", color=META, lw=0.6, shrinkA=1, shrinkB=2))
    ax.set_xlim(-14.5, 12.5); ax.set_ylim(-14.5, 12.5); ax.set_xticks([-10, -5, 0, 5, 10]); ax.set_yticks([-10, -5, 0, 5, 10])
    ax.set_xlabel(f"functional − ATcT,\n{UNIT}"); ax.set_ylabel(f"UMA-m − ATcT,\n{UNIT}"); ax.grid(color=GRIDC, lw=0.5); ax.set_axisbelow(True)
    ax.set_title(f"Its errors are those of\nthe functional (n = {len(A)})", pad=8); letter(ax, "b", dx=-0.5)
    ax = axes[2]; g = lambda route: S2[(S2.subset == "tier A+") & (S2.route == route)].iloc[0]; b = BS[(BS.model == "uma-m") & (BS.subset == "tier A+")].iloc[0]
    rows = [("dft", "raw atomisation", g("wB97M-V/def2-TZVPD, raw atomisation")), ("dft", "+ atomic spin–orbit", g("wB97M-V/def2-TZVPD, raw atomisation + atomic spin-orbit")), ("dft", "+ atom equivalents", g("wB97M-V/def2-TZVPD, atom equivalents")),
            ("uma-m", "raw atomisation", g("UMA-m 1.1, raw atomisation")), ("uma-m", "+ atomic spin–orbit", g("UMA-m 1.1, raw atomisation + atomic spin-orbit")), ("uma-m", "+ atom equivalents", g("UMA-m 1.1, atom equivalents")),
            ("uma-m", f"bond separation (n = {int(b.n)})", pd.Series(dict(u95=b.u95_bond_sep, u95_lo=b.u95_bs_lo, u95_hi=b.u95_bs_hi))),
            ("aimnet2", "AIMNet2", g("AIMNet2, atom equivalents")), ("mace-off23-medium", "MACE-OFF23 medium", g("MACE-OFF23 medium, atom equivalents"))]
    ys = np.arange(len(rows))[::-1].astype(float); ys[:3] += 0.8; ys[3:7] += 0.4
    for y, (m, lab_, r) in zip(ys, rows):
        ax.plot([r.u95_lo, r.u95_hi], [y, y], color=COL[m], lw=1.6, solid_capstyle="round"); ax.plot(r.u95, y, **mstyle(m))
    ax.set_yticks(ys); ax.set_yticklabels([l for _, l, _ in rows], fontsize=8); ax.tick_params(axis="y", length=0)
    for y0, m in [(ys[0] + 0.55, "dft"), (ys[3] + 0.55, "uma-m"), (ys[7] + 0.55, None)]:
        ax.text(-0.02, y0, NAME[m] if m else "with atom equivalents", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8, color=COL[m] if m else INK, fontweight="bold")
    ax.set_xlim(0, 13); ax.set_ylim(-0.6, ys[0] + 1.0); ax.set_xlabel(f"$u_{{95}}$ on the ATcT tier,\n{UNIT}"); ax.grid(axis="x", color=GRIDC, lw=0.6); ax.set_axisbelow(True)
    ax.set_title("Routes to the enthalpy\nof formation", pad=8); letter(ax, "c", dx=-1.0)
    save(fig, "fig2_potential_and_functional", 7.0)

# ------------------------------------------------------------------------------------------------ Figure 3
def fig3(B, EV):
    REP = ["uma-m", "aimnet2", "mace-off23-medium", "egret-1", "egret-1e", "ani-1ccx", "ani-2x", "xtb-gfn2"]; SH = {**NAME, "mace-off23-medium": "MACE-OFF23 m."}
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.5), gridspec_kw=dict(width_ratios=[1.35, 1], wspace=0.5))
    ax = axes[0]; nA = int((B.evaluate & (B.tier == "A+")).sum()); nall = int(B.evaluate.sum())
    Call = pd.read_csv(EVAL / "error_correlation_pearson_all.csv", index_col=0).loc[REP, REP].values; CA = pd.read_csv(EVAL / "error_correlation_pearson_tier_Aplus.csv", index_col=0).loc[REP, REP].values
    C = np.where(np.tri(len(REP), k=-1, dtype=bool), Call, CA); Cm = np.ma.masked_where(np.eye(len(REP), dtype=bool), C)
    cmap = plt.get_cmap("RdBu_r").copy(); cmap.set_bad("#EDEDED"); im = ax.imshow(Cm, cmap=cmap, vmin=-1, vmax=1)
    for i in range(len(REP)):
        for j in range(len(REP)):
            if i != j: ax.text(j, i, f"{C[i, j]:.2f}".replace("-0.", "−.").replace("0.", "."), ha="center", va="center", fontsize=7, color=("white" if abs(C[i, j]) > 0.6 else INK))
    ax.set_xticks(range(len(REP))); ax.set_yticks(range(len(REP))); ax.set_xticklabels([SH[m] for m in REP], rotation=45, ha="right", rotation_mode="anchor"); ax.set_yticklabels([SH[m] for m in REP])
    [s_.set_visible(False) for s_ in ax.spines.values()]; ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=ax, shrink=0.72, pad=0.03, aspect=22, ticks=[-1, -0.5, 0, 0.5, 1]); cb.outline.set_visible(False); cb.set_label("Pearson correlation of the errors", fontsize=8)
    ax.set_title(f"Above the diagonal: ATcT tier (n = {nA})\nbelow: all molecules (n = {nall})", pad=8); letter(ax, "a", dx=-0.5, dy=1.04)
    ax = axes[1]; SE = pd.read_csv(EVAL / "shared_error_by_tier.csv"); SE = SE[SE.models.str.startswith("ωB97M-trained")]; tiers = ["A+", "A", "B", "C"]; x = np.arange(4)
    for off, match, fill, lab in [(-0.14, "none", COL["uma-m"], "shared, all molecules of the tier"), (0.14, "size and composition matched to tier A+", "white", "shared, matched to the ATcT tier")]:
        r = SE[SE.matching == match].set_index("tier").reindex(tiers); ok = r.sd_shared.notna().values
        ax.errorbar((x + off)[ok], r.sd_shared[ok], yerr=[(r.sd_shared - r.sd_shared_lo)[ok], (r.sd_shared_hi - r.sd_shared)[ok]], ls="none", marker="o", ms=5.2, mfc=fill, mec=COL["uma-m"], mew=1.2, ecolor=COL["uma-m"], elinewidth=1.0, label=lab)
    r = SE[SE.matching == "none"].set_index("tier").reindex(tiers)
    ax.errorbar(x, r.sd_specific, yerr=[r.sd_specific - r.sd_specific_lo, r.sd_specific_hi - r.sd_specific], ls="none", marker="s", ms=4.4, mfc=META, mec=META, ecolor=META, elinewidth=1.0, label="specific to one potential")
    ax.set_xticks(x); ax.set_xticklabels(["ATcT", "A", "B", "C"]); ax.set_xlabel("tier of the reference value"); ax.set_ylabel(f"standard deviation, {UNIT}"); ax.set_ylim(0, 6.3); ax.set_xlim(-0.5, 3.5)
    ax.grid(axis="y", color=GRIDC, lw=0.6); ax.set_axisbelow(True); ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.22), ncol=1, borderaxespad=0, handletextpad=0.3)
    ax.set_title("The error shared by three\npotentials grows from tier to tier", pad=8); letter(ax, "b", dx=-0.3, dy=1.04)
    save(fig, "fig3_shared_error", 7.0)

# ------------------------------------------------------------------------------------------------ Figure 4
SHORTNAME = {"pentafluoro(trifluoromethyl)benzene": "octafluorotoluene", "3,4-dihydroxy-3-cyclobutene-1,2-dione": "squaric acid", "2,4,6-cycloheptatriene-1-one": "tropone", "propyleneimine": "2-methylaziridine",
             "bishydroxymethylperoxide": "bis(hydroxymethyl) peroxide", "hexafluoropropylene": "hexafluoropropene"}
def fig4(B, EV):
    ES = pd.read_csv(EVAL / "errors_cv_wide_screening.csv", index_col=0); CS = pd.read_csv(EVAL / "contradicted_reference_values_screening.csv", index_col=0)
    tier = B.tier.reindex(ES.index); e = ES["uma-m"]; con = e.index.isin(CS.index); rng = np.random.default_rng(4)
    fig, axes = plt.subplots(1, 2, figsize=(6.9, 4.0), gridspec_kw=dict(width_ratios=[1.0, 1], wspace=1.05))
    ax = axes[0]; tl = ["A+", "A", "B", "C"]
    for k, t in enumerate(tl):
        m = (tier == t).values; xj = k + rng.uniform(-0.3, 0.3, int(m.sum())); cc = con[m]
        ax.plot(xj[~cc], e[m][~cc], ls="none", marker="o", ms=2.6, mfc=COL["uma-m"], mec="none", alpha=0.45, zorder=1)
        ax.plot(xj[cc], e[m][cc], ls="none", marker="D", ms=3.4, mfc=COL["mace-off23-medium"], mec="white", mew=0.3, zorder=2)
    ax.axhline(0, color=META, lw=0.8, zorder=0); ax.set_ylim(-56, 46); ax.set_xlim(-0.6, 3.6)
    ax.set_xticks(range(4)); ax.set_xticklabels([f"{l}\n{int(((tier == t).values & con).sum())} of\n{int((tier == t).sum())}" for l, t in zip(["ATcT", "A", "B", "C"], tl)])
    ax.set_xlabel("tier of the reference value\n(contradicted values of all values)"); ax.set_ylabel(f"UMA-m − reference, {UNIT}"); ax.grid(axis="y", color=GRIDC, lw=0.5); ax.set_axisbelow(True)
    ax.legend(handles=[Line2D([], [], marker="D", ls="none", ms=3.8, mfc=COL["mace-off23-medium"], mec="white", mew=0.3, label=f"contradicted by every lineage (n = {int(con.sum())})"),
                       Line2D([], [], marker="o", ls="none", ms=3.2, mfc=COL["uma-m"], mec="none", alpha=0.6, label="other molecules")], loc="upper center", bbox_to_anchor=(0.4, -0.3), ncol=1, borderaxespad=0, handletextpad=0.2)
    ax.set_title("Most contradicted values\nare single values (tier B)", pad=8); letter(ax, "a", dx=-0.3)
    ax = axes[1]; top = CS.head(20); yy = np.arange(len(top))[::-1]; ax.axvline(0, color=META, lw=0.8)
    code = lambda c: "i" if str(c).startswith("i:") else "ii" if str(c).startswith("ii:") else "iii" if str(c).startswith("iii:") else "c"
    for y, (idx, r) in zip(yy, top.iterrows()):
        ax.plot(r.wB97M_lineages_median, y, marker="o", ms=4.8, color=COL["uma-m"], ls="none", zorder=3)
        if np.isfinite(r["ani-1ccx"]): ax.plot(r["ani-1ccx"], y, **mstyle("ani-1ccx", ms=4.4), zorder=3)
        if np.isfinite(r["ani-2x"]): ax.plot(r["ani-2x"], y, **mstyle("ani-2x", ms=4.6), zorder=3)
        ax.text(1.04, y, code(r.curation_category), transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7, fontweight="bold")
    short = lambda n, k=31: SHORTNAME.get(n, n if len(n) <= k else n[:k - 1] + "…")
    ax.set_yticks(yy); ax.set_yticklabels([short(r["name"]) for _, r in top.iterrows()]); ax.tick_params(axis="y", length=0); ax.set_ylim(-0.7, len(top) - 0.3)
    ax.set_xlim(-66, 46); ax.set_xlabel(f"model − compiled value, {UNIT}"); ax.grid(axis="x", color=GRIDC, lw=0.6); ax.set_axisbelow(True)
    ax.legend(handles=[Line2D([], [], marker="o", color=COL["uma-m"], ls="none", ms=4.8, label="median of UMA-m, AIMNet2, MACE-OFF23 m."), Line2D([], [], label="ANI-1ccx", **mstyle("ani-1ccx", ms=4.4)), Line2D([], [], label="ANI-2x", **mstyle("ani-2x", ms=4.6))],
              loc="upper center", bbox_to_anchor=(0.2, -0.2), ncol=1, borderaxespad=0, handletextpad=0.2)
    ax.set_title("The twenty largest contradictions;\nevidence category at the right", pad=8); letter(ax, "b", dx=-0.95)
    save(fig, "fig4_contradicted_values", 7.0)

# ------------------------------------------------------------------------------------------------ Figure 5
def fig5(B, EV):
    T = pd.read_csv(EVAL / "training_membership_tests.csv"); order = MODELS; ys = np.arange(len(order))[::-1]
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.3), sharey=True, gridspec_kw=dict(wspace=0.1))
    for k, (ax, mem, ttl) in enumerate(zip(axes, ["SPICE 1.x inputs", "QM9"], ["SPICE input molecules", "QM9 molecules"])):
        for comp, dy, filled in [("stratified by size, composition and tier", 0.14, True), ("unadjusted", -0.14, False)]:
            d = T[(T.membership == mem) & (T.comparison == comp)].set_index("model")
            for y, m in zip(ys, order):
                r = d.loc[m]; ax.plot([r.lo, r.hi], [y + dy, y + dy], color=COL[m], lw=1.4 if filled else 0.9, solid_capstyle="round", alpha=1 if filled else 0.75)
                ax.plot(r.MAD_members_minus_nonmembers, y + dy, marker=MK[m], ms=5.0 if filled else 3.8, mfc=COL[m] if filled else "white", mec=COL[m], mew=1.1, ls="none")
        n1 = int(T[(T.membership == mem) & (T.comparison == "unadjusted") & (T.model == "uma-m")].n_members.iloc[0])
        ax.axvline(0, color=META, lw=0.8, zorder=0); ax.set_xlim(-5.4, 5.9); ax.grid(axis="x", color=GRIDC, lw=0.6); ax.set_axisbelow(True)
        ax.set_title(f"{ttl} (n = {n1})", pad=6, x=0.06); letter(ax, "ab"[k], dx=(-0.5 if k == 0 else -0.02))
    axes[0].set_yticks(ys); axes[0].set_yticklabels([NAME[m] for m in order], fontsize=8); axes[0].tick_params(axis="y", length=0); axes[1].tick_params(axis="y", length=0); axes[0].set_ylim(-0.7, len(order) - 0.3)
    fig.supxlabel(f"mean absolute deviation, members − non-members, {UNIT}\n(negative: members are predicted better)", fontsize=9, y=-0.07)
    axes[0].legend(handles=[Line2D([], [], marker="o", color=META, ls="-", lw=1.4, ms=5, label="stratified by size, composition and tier"), Line2D([], [], marker="o", mfc="white", color=META, ls="-", lw=0.9, ms=3.8, label="unadjusted")],
                   loc="upper left", bbox_to_anchor=(-0.02, -0.33), ncol=2, borderaxespad=0, columnspacing=1.2)
    save(fig, "fig5_training_membership", 7.0)

# ------------------------------------------------------------------------------------------------ Figure 6
def fig6(B, EV):
    fig, axes = plt.subplots(1, 2, figsize=(7.9, 3.2), gridspec_kw=dict(width_ratios=[1.1, 1.0], wspace=0.26))
    bins = [("1–3", 1, 3), ("4–6", 4, 6), ("7–9", 7, 9), ("10–12", 10, 12), ("13–15", 13, 15), ("16–33", 16, 99)]; xb = np.arange(len(bins)); ax = axes[0]
    for m in SHOWN:
        E = EV[m]; v = [u95(E.err_cv[(E.n_heavy >= a) & (E.n_heavy <= b)]) for _, a, b in bins]; ax.plot(xb, v, **mstyle(m, ms=4.6, ls="-", lw=1.0), label=NAME[m])
    E = EV["uma-m"]; nb = [int(((E.n_heavy >= a) & (E.n_heavy <= b)).sum()) for _, a, b in bins]
    ax.set_xticks(xb); ax.set_xticklabels([f"{l}\nn = {n}" for (l, _, _), n in zip(bins, nb)]); ax.set_yscale("log"); ax.set_ylim(1.5, 130); logticks(ax, [2, 5, 10, 20, 50, 100], "y")
    ax.set_xlabel("heavy atoms"); ax.set_ylabel(f"$u_{{95}}$, {UNIT}"); ax.grid(axis="y", color=GRIDC, lw=0.6); ax.set_axisbelow(True)
    ax.set_title("The uncertainty rises beyond\ntwelve heavy atoms", pad=8); letter(ax, "a", dx=-0.2)
    dip = B.charge_class.fillna("").str.startswith("standard dipolar group")
    classes = [("hydro-\ncarbons", lambda E: (E.n_N == 0) & (E.n_O == 0) & (E.n_F == 0)), ("C, H, O\nonly", lambda E: (E.n_O > 0) & (E.n_N == 0) & (E.n_F == 0)), ("with N", lambda E: E.n_N > 0), ("with F", lambda E: E.n_F > 0),
               ("charge-\nseparated", lambda E: dip.reindex(E.index).fillna(False).astype(bool))]
    ax = axes[1]; xc = np.arange(len(classes))
    for i, m in enumerate(SHOWN):
        E = EV[m]; off = (i - (len(SHOWN) - 1) / 2) * 0.1; v = [(u95(E.err_cv[f(E)]) if int(f(E).sum()) >= 5 else np.nan) for _, f in classes]
        ax.plot(xc + off, v, **mstyle(m, ms=4.6), label=NAME[m])
    E = EV["uma-m"]; nc = [int(f(E).sum()) for _, f in classes]
    ax.set_xticks(xc); ax.set_xticklabels([f"{l}\nn = {n}" for (l, _), n in zip(classes, nc)]); ax.set_yscale("log"); ax.set_ylim(1.5, 130); logticks(ax, [2, 5, 10, 20, 50, 100], "y"); ax.set_xlim(-0.6, len(classes) - 0.4)
    ax.set_xlabel("chemical class"); ax.grid(axis="y", color=GRIDC, lw=0.6); ax.set_axisbelow(True); ax.set_title("Fluorine and charge-separated groups\ncarry the largest uncertainties", pad=8); letter(ax, "b", dx=-0.12)
    h, l = axes[0].get_legend_handles_labels(); fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=4, columnspacing=1.2, handletextpad=0.3)
    save(fig, "fig6_size_and_chemistry", 7.0)

# ------------------------------------------------------------------------------------------------ Figure 7
def fig7(B, EV):
    I = pd.read_csv(EVAL / "protocol_enthalpy_increment_vs_atct_uma-m_per_molecule.csv"); W = pd.read_csv(EVAL / "bond_separation_errors_per_molecule.csv", index_col=0)
    fig, axes = plt.subplots(1, 2, figsize=(7.3, 3.1), gridspec_kw=dict(wspace=0.5))
    ax = axes[0]; rng = np.random.default_rng(3); xr = np.minimum(I.n_rot.values, 7)
    ax.plot(xr + rng.uniform(-0.16, 0.16, len(I)), I.difference, ls="none", marker="o", ms=3.0, mfc=COL["uma-m"], mec="white", mew=0.3, alpha=0.8)
    for k in sorted(set(xr)):
        v = I.difference[xr == k]
        if len(v) >= 3: ax.plot([k - 0.3, k + 0.3], [v.median()] * 2, color=INK, lw=1.6)
    ax.axhline(0, color=META, lw=0.8, zorder=0); j = I.difference.idxmin()
    ax.annotate(I.name[j], (xr[j], I.difference[j]), xytext=(xr[j] - 2.6, I.difference[j] + 0.1), fontsize=8, arrowprops=dict(arrowstyle="-", color=META, lw=0.6, shrinkA=1, shrinkB=3))
    ax.set_xlabel("rotatable bonds"); ax.set_ylabel("H(298.15 K) − H(0 K),\nUMA-m − ATcT, " + UNIT); ax.set_xticks(range(0, 8)); ax.set_ylim(-2.3, 0.8); ax.grid(axis="y", color=GRIDC, lw=0.6); ax.set_axisbelow(True)
    ax.set_title(f"One harmonic conformer misses\nenthalpy of flexible molecules (n = {len(I)})", pad=8); letter(ax, "a", dx=-0.3)
    ax.text(0.03, 0.05, "bar: median", transform=ax.transAxes, fontsize=8, color=META)
    ax = axes[1]; U = EV["uma-m"]; ids = np.array([i for i in W.index if B.tier.get(i) == "A+" and np.isfinite(W.loc[i, "uma-m"]) and i in U.index]); nh = B.n_heavy.reindex(ids).values
    routes = [("raw\natomisation", U.err_raw.reindex(ids).values), ("atom\nequivalents", U.err_cv.reindex(ids).values), ("bond\nseparation", W.loc[ids, "uma-m"].values)]
    for off, lab, mask, fill in [(-0.13, f"3 to 5 heavy atoms (n = {int((nh <= 5).sum())})", nh <= 5, COL["uma-m"]), (0.13, f"6 or more (n = {int((nh >= 6).sum())})", nh >= 6, "white")]:
        v = np.array([u95(e[mask]) for _, e in routes]); cc = np.array([ci(e[mask]) for _, e in routes])
        ax.errorbar(np.arange(3) + off, v, yerr=[v - cc[:, 0], cc[:, 1] - v], ls="none", marker="o", ms=5.2, mfc=fill, mec=COL["uma-m"], mew=1.2, ecolor=COL["uma-m"], elinewidth=1.0, label=lab)
    ax.set_xticks(range(3)); ax.set_xticklabels([r for r, _ in routes]); ax.set_xlim(-0.5, 2.5); ax.set_ylim(0, 7.4); ax.set_ylabel(f"$u_{{95}}$ on the ATcT tier, {UNIT}"); ax.grid(axis="y", color=GRIDC, lw=0.6); ax.set_axisbelow(True)
    ax.legend(loc="lower left", borderaxespad=0.3); ax.set_title("Bond separation is the best route\nfor small molecules only (UMA-m)", pad=8); letter(ax, "b", dx=-0.24)
    save(fig, "fig7_protocol", 7.0)

def main(which=None):
    style(); B, EV = load()
    for k, f in enumerate([fig1, fig2, fig3, fig4, fig5, fig6, fig7], 1):
        if which is None or k in which: f(B, EV)

if __name__ == "__main__":
    main([int(a) for a in sys.argv[1:]] or None)
