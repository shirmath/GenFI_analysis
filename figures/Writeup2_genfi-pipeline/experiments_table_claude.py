"""Experiments-by-proteins table only (panel A of the GenFI pipeline cartoon, 12-04 whiteboard)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

PC, PROT, GREY = "#2b2b2b", "#1b7f79", "#8a8a8a"
cols = ["Phase\ncontrast", "Protein\n1", "Protein\n2", "Protein\n3", "Protein\n4", "…", "Protein\n40"]
n_exp, x0, y0, cw, rh = 6, 1.0, 0.1, 0.9, 0.7
rows = ["Exp. 1", "Exp. 2", "Exp. 3", "Exp. 4", "⋮", "Exp. 40"]
prot_col = [1, 2, 3, 4, None, 6]  # column holding the ticked protein
fig, ax = plt.subplots(figsize=(8.1, 5.5))
ax.set_xlim(0, x0 + len(cols) * cw + 0.2); ax.set_ylim(0, y0 + n_exp * rh + 0.9); ax.axis("off")
ax.add_patch(Rectangle((x0, y0), cw, n_exp * rh, fc="#ececec", ec="none", zorder=0))
for j, c in enumerate(cols):
    ax.text(x0 + (j + .5) * cw, y0 + n_exp * rh + 0.38, c, ha="center", va="center", fontsize=11,
            color=PC if j == 0 else PROT, fontweight="bold")
for i in range(n_exp + 1):
    ax.plot([x0, x0 + len(cols) * cw], [y0 + i * rh] * 2, color="#555", lw=1)
for j in range(len(cols) + 1):
    ax.plot([x0 + j * cw] * 2, [y0, y0 + n_exp * rh], color="#555", lw=1)
for i in range(n_exp):
    yc = y0 + (n_exp - i - .5) * rh
    if rows[i] == "⋮":
        ax.text(x0 - 0.15, yc, "⋮", ha="right", va="center", fontsize=16)
        for j in range(len(cols)):
            ax.text(x0 + (j + .5) * cw, yc, "⋱" if j == 5 else "⋮", ha="center", va="center", fontsize=14, color=GREY)
        continue
    ax.text(x0 - 0.15, yc, rows[i], ha="right", va="center", fontsize=11)
    ax.text(x0 + .5 * cw, yc, "✓", ha="center", va="center", fontsize=17, color=PC)
    ax.text(x0 + (prot_col[i] + .5) * cw, yc, "✓", ha="center", va="center", fontsize=17, color=PROT)
    ax.text(x0 + 5.5 * cw, yc, "⋯", ha="center", va="center", fontsize=14, color=GREY)
fig.tight_layout()
fig.savefig("fig_experiments_table_claude.png", dpi=200); fig.savefig("fig_experiments_table_claude.pdf")
