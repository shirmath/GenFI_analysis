"""GenFI pipeline cartoon (slide 2 of the Aim 3 exam talk, from the 12-04 whiteboard).
Left: experiments-by-proteins table -- phase contrast (X) in every experiment, one protein each.
Right: one generator per protein maps X to a generated channel; networks are inferred from the
generated channels, including pairs never co-imaged."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

PC, PROT, GEN, GREY = "#2b2b2b", "#1b7f79", "#c4571a", "#8a8a8a"
fig, ax = plt.subplots(figsize=(13, 5.6))
ax.set_xlim(0, 13); ax.set_ylim(0, 5.6); ax.axis("off")

# ---- Panel A: table ----
cols = ["Phase\ncontrast\n(X)", "Protein\n1", "Protein\n2", "Protein\n3", "Protein\n4", "…"]
n_exp = 5
x0, y0, cw, rh = 1.15, 0.9, 0.78, 0.62
ax.text(0.2, 5.3, "A  What is imaged", fontsize=13, fontweight="bold", va="center")
ax.text(0.2, 4.95, "one protein per experiment, always with phase contrast", fontsize=9.5, color=GREY, va="center")
for j, c in enumerate(cols):
    ax.text(x0 + (j + .5) * cw, y0 + n_exp * rh + 0.38, c, ha="center", va="center", fontsize=9,
            color=PC if j == 0 else PROT, fontweight="bold")
ax.add_patch(Rectangle((x0, y0), cw, n_exp * rh, fc="#ececec", ec="none", zorder=0))
for i in range(n_exp + 1):
    ax.plot([x0, x0 + len(cols) * cw], [y0 + i * rh] * 2, color="#555", lw=1)
for j in range(len(cols) + 1):
    ax.plot([x0 + j * cw] * 2, [y0, y0 + n_exp * rh], color="#555", lw=1)
for i in range(n_exp):
    yc = y0 + (n_exp - i - .5) * rh
    ax.text(x0 - 0.15, yc, f"Exp. {i+1}", ha="right", va="center", fontsize=9.5)
    ax.text(x0 + .5 * cw, yc, "✓", ha="center", va="center", fontsize=14, color=PC)
    if i < 4:  # one protein per experiment
        ax.text(x0 + (i + 1.5) * cw, yc, "✓", ha="center", va="center", fontsize=14, color=PROT)
for i in range(n_exp):
    ax.text(x0 + 5.5 * cw, y0 + (n_exp - i - .5) * rh, "⋯", ha="center", va="center", fontsize=12, color=GREY)
ax.text(x0 + 3 * cw, y0 - 0.3, "no two proteins are ever observed together", ha="center",
        fontsize=9.5, color=GEN, style="italic")

# ---- Panel B: generators ----
ax.text(6.0, 5.3, "B  GenFI", fontsize=13, fontweight="bold", va="center")
ax.text(6.0, 4.95, "one generator per protein: X → generated channel", fontsize=9.5, color=GREY, va="center")
def box(x, y, w, h, txt, fc, ec, fs=10, tc="black"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08", fc=fc, ec=ec, lw=1.4))
    ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, color=tc)
def arrow(p, q, c="#444", ls="-", lw=1.5):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=12, color=c, lw=lw, ls=ls))

box(6.0, 2.3, 1.15, 1.0, "Phase\ncontrast\nimage X", "#ececec", PC)
ys = [4.15, 3.35, 2.55, 1.75]
for k, y in enumerate(ys):
    box(8.0, y - 0.28, 1.15, 0.56, f"generator\ng{k+1}", "white", GEN, fs=9.5)
    box(9.65, y - 0.28, 1.25, 0.56, f"generated\nchannel $\\hat{{P}}_{k+1}$", "#fbe9dc", GEN, fs=9.5)
    arrow((7.2, 2.8), (7.98, y)); arrow((9.17, y), (9.63, y), c=GEN)
ax.text(8.575, 1.2, "⋮", ha="center", fontsize=14); ax.text(10.325, 1.2, "⋮", ha="center", fontsize=14)
ax.text(8.9, 0.55, "all channels for every cell and time point,\nfrom a single phase-contrast movie",
        ha="center", va="center", fontsize=9.5, color=GREY)

# ---- Panel C: network ----
ax.text(11.45, 5.3, "C  Network", fontsize=13, fontweight="bold", va="center")
ax.text(11.45, 4.95, "inferred from channels", fontsize=9.5, color=GREY, va="center")
import math
nodes = [(12.0, 3.95), (12.7, 3.2), (12.35, 2.35), (11.75, 3.1)]
for a, b in [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]:
    arrow(nodes[a], nodes[b], c=GEN, lw=1.2, ls="--" if (a, b) in [(0, 2)] else "-")
for k, (x, y) in enumerate(nodes):
    ax.add_patch(plt.Circle((x, y), 0.19, fc="#fbe9dc", ec=GEN, lw=1.4, zorder=3))
    ax.text(x, y, f"$\\hat{{P}}_{k+1}$", ha="center", va="center", fontsize=9, zorder=4)
arrow((11.0, 2.8), (11.3, 2.8), c="#444")
ax.text(12.0, 0.95, "dashed edge: a pair never co-imaged;\nnot identified from the data alone",
        ha="center", va="center", fontsize=9, color=GEN)

fig.tight_layout()
fig.savefig("fig_genfi_pipeline_claude.png", dpi=200); fig.savefig("fig_genfi_pipeline_claude.pdf")
