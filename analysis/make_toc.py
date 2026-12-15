#!/usr/bin/env python3
"""TOC / abstract graphic for JPCA: 3.25 x 1.75 in, sans-serif >= 6 pt, Wong palette, fully vector (PDF) + 300/600 dpi rasters.
Left: molecule -> pretrained ML potential (engine) -> ΔfH°(298 K).  Right: cross-validated error of UMA-m against the reference
value, one strip per provenance class of the reference (ATcT / several compiled values / single compiled value)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Ellipse, FancyArrowPatch, FancyBboxPatch
from matplotlib import font_manager
from pathlib import Path
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdDepictor

OUT = Path(__file__).resolve().parent / "output" / "figures"; OUT.mkdir(parents=True, exist_ok=True)
for f in ["/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf", "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf"]:
    font_manager.fontManager.addfont(f)
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 6.5, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans",
                     "mathtext.it": "Liberation Sans:italic", "mathtext.bf": "Liberation Sans:bold"})
BLUE, GREEN, ORANGE, VERM, GREY = "#0072B2", "#009E73", "#E69F00", "#D55E00", "#5A5A5A"
EVAL = Path(__file__).resolve().parent / "output" / "eval" / "uma-m_evaluated.csv"
W, H = 3.25, 1.75                      # inches
LW = 0.44                              # left column width (fraction)
LX_IN, LY_IN = W * LW, H               # inches spanned by the left axes

M = pd.read_csv(EVAL); M = M[M.err_cv.notna()]
groups = [("ATcT", M.tier == "A+", BLUE), ("several\nvalues", (M.tier != "A+") & (M.n_values >= 2), GREEN), ("single\nvalue", (M.tier != "A+") & (M.n_values == 1), ORANGE)]

fig = plt.figure(figsize=(W, H), dpi=300); fig.patch.set_facecolor("white")
ax = fig.add_axes([0.0, 0.0, LW, 1.0]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
X = lambda x_in: x_in / LX_IN          # inches -> axes data
Y = lambda y_in: y_in / LY_IN

# ------------------------------------------------------------------ molecule, drawn as vector lines + labels
def draw_molecule(smiles, cx_in, cy_in, bond_in=0.125, lw=0.9):
    m = Chem.MolFromSmiles(smiles); Chem.Kekulize(m, clearAromaticFlags=True); rdDepictor.Compute2DCoords(m)
    c = m.GetConformer(); P = np.array([[c.GetAtomPosition(i).x, c.GetAtomPosition(i).y] for i in range(m.GetNumAtoms())])
    P = (P - P.mean(0)) * (bond_in / 1.5)                                   # inches, centred
    ACOL = {"O": "#C00000", "N": BLUE, "F": GREEN}
    lab = {}
    for a in m.GetAtoms():
        if a.GetSymbol() != "C":
            lab[a.GetIdx()] = (a.GetSymbol() + ("H" if a.GetTotalNumHs() == 1 else f"H{a.GetTotalNumHs()}" if a.GetTotalNumHs() > 1 else ""), ACOL.get(a.GetSymbol(), "black"))
    ri = m.GetRingInfo()
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx(); p, q = P[i].copy(), P[j].copy(); v = q - p; L = np.linalg.norm(v); u = v / L
        if i in lab: p = p + u * 0.30 * L
        if j in lab: q = q - u * 0.30 * L
        n = np.array([-u[1], u[0]]); off = 0.022
        if b.GetBondType() == Chem.BondType.DOUBLE:
            rings = [r for r in ri.AtomRings() if i in r and j in r]
            if rings:                                                      # inner line towards the ring centre, shortened
                cen = P[list(rings[0])].mean(0); side = np.sign(np.dot(cen - P[i], n)) or 1
                p2, q2 = p + side * n * off * 1.6 + u * 0.12 * L, q + side * n * off * 1.6 - u * 0.12 * L
                ax.plot([X(cx_in + p[0]), X(cx_in + q[0])], [Y(cy_in + p[1]), Y(cy_in + q[1])], color="black", lw=lw, solid_capstyle="round", zorder=3)
                ax.plot([X(cx_in + p2[0]), X(cx_in + q2[0])], [Y(cy_in + p2[1]), Y(cy_in + q2[1])], color="black", lw=lw, solid_capstyle="round", zorder=3)
            else:
                for s in (-1, 1):
                    ax.plot([X(cx_in + p[0] + s * n[0] * off), X(cx_in + q[0] + s * n[0] * off)], [Y(cy_in + p[1] + s * n[1] * off), Y(cy_in + q[1] + s * n[1] * off)],
                            color="black", lw=lw, solid_capstyle="round", zorder=3)
        else:
            ax.plot([X(cx_in + p[0]), X(cx_in + q[0])], [Y(cy_in + p[1]), Y(cy_in + q[1])], color="black", lw=lw, solid_capstyle="round", zorder=3)
    for k, (t, col) in lab.items():
        ax.text(X(cx_in + P[k, 0]), Y(cy_in + P[k, 1]), t, ha="center", va="center", fontsize=6.5, fontweight="bold", color=col, zorder=4)
    return P

draw_molecule("O=C(O)c1ccc(F)cc1", cx_in=LX_IN / 2 - 0.02, cy_in=1.525)      # p-fluorobenzoic acid (benchmark B1417)

# ------------------------------------------------------------------ engine (gear) and labels
def gear(cx_in, cy_in, r_out, r_in, teeth=11):
    ang = np.linspace(0, 2 * np.pi, teeth * 4, endpoint=False); pts = []
    for i, a in enumerate(ang):
        r = r_out if (i % 4) in (0, 1) else r_in
        pts.append((X(cx_in + r * np.cos(a)), Y(cy_in + r * np.sin(a))))
    return pts
gx, gy, R = LX_IN / 2, 0.955, 0.18
ax.add_patch(Polygon(gear(gx, gy, R, R * 0.78), closed=True, facecolor=BLUE, edgecolor="none", zorder=3))
ax.add_patch(Ellipse((X(gx), Y(gy)), 2 * R * 0.50 / LX_IN, 2 * R * 0.50 / LY_IN, facecolor="white", edgecolor="none", zorder=4))
ax.text(X(gx), Y(gy), "ML", ha="center", va="center", fontsize=6.5, fontweight="bold", color=BLUE, zorder=5)
ax.text(X(gx), Y(0.745), "pretrained ML potential", ha="center", va="top", fontsize=6.5, fontweight="bold", color="black", zorder=5)
ax.text(X(gx), Y(0.635), "conformers · optimisation\nfrequencies · RRHO · atomisation", ha="center", va="top", fontsize=6, color=GREY, linespacing=1.15, zorder=5)
for y0, y1 in [(1.315, 1.155), (0.425, 0.285)]:
    ax.add_patch(FancyArrowPatch((X(gx), Y(y0)), (X(gx), Y(y1)), arrowstyle="-|>", mutation_scale=6, lw=0.8, color=GREY, zorder=5))
ax.add_patch(FancyBboxPatch((X(gx - 0.47), Y(0.05)), X(0.94), Y(0.21), boxstyle="round,pad=0.008,rounding_size=0.03", facecolor="#FFF4E0", edgecolor=ORANGE, lw=0.7, zorder=3))
ax.text(X(gx), Y(0.155), r"$\mathbf{\Delta_{f}}$H°(298 K)", ha="center", va="center", fontsize=7.5, fontweight="bold", color="black", zorder=5)

# ------------------------------------------------------------------ right panel: error strips by provenance of the reference
bx = fig.add_axes([0.565, 0.235, 0.42, 0.66])
rng = np.random.default_rng(0)
for i, (lab, mask, col) in enumerate(groups):
    e = M.loc[mask, "err_cv"].values; x = i + rng.uniform(-0.3, 0.3, len(e)); inside = np.abs(e) <= 11.5
    bx.scatter(x[inside], e[inside], s=1.6, color=col, alpha=0.55, linewidths=0, zorder=3)
    for xi, ei in zip(x[~inside], e[~inside]):
        bx.plot([xi], [np.sign(ei) * 11.6], marker="^" if ei > 0 else "v", ms=1.8, color=col, alpha=0.85, mew=0, zorder=3)
bx.axhline(0, color=GREY, lw=0.5, ls=(0, (3, 2)), zorder=2)
bx.set_xlim(-0.55, 2.55); bx.set_ylim(-12, 12)
bx.set_xticks([0, 1, 2]); bx.set_xticklabels([g[0] for g in groups], fontsize=6, linespacing=0.95)
bx.set_yticks([-10, 0, 10]); bx.tick_params(axis="both", length=1.5, pad=1.5, labelsize=6)
bx.set_ylabel("error (kcal/mol)", fontsize=6.5, labelpad=1)
for s in ["top", "right"]: bx.spines[s].set_visible(False)
bx.set_title("ML potential vs. reference", fontsize=6.5, fontweight="bold", pad=2)
fig.text(0.565 + 0.42 / 2, 0.025, "provenance of the reference value", ha="center", va="bottom", fontsize=6, color=GREY)
bx.annotate("contradicted\nvalues", xy=(1.1, 11.2), xytext=(0.0, 8.6), fontsize=6, color=VERM, ha="center", va="center", linespacing=0.95,
            arrowprops=dict(arrowstyle="-|>", color=VERM, lw=0.5, mutation_scale=5, shrinkA=0, shrinkB=2, connectionstyle="arc3,rad=0.12"))

fig.savefig(OUT / "TOC_graphic.png", dpi=600, facecolor="white")
fig.savefig(OUT / "TOC_graphic.pdf", facecolor="white")
fig.savefig(OUT / "_toc300.png", dpi=300, facecolor="white")
im = Image.open(OUT / "_toc300.png").convert("RGB"); im.save(OUT / "TOC_graphic.tif", compression="tiff_lzw", dpi=(300, 300))
print("size at 300 dpi:", im.size, "->", im.size[0] / 300, "x", im.size[1] / 300, "in")
