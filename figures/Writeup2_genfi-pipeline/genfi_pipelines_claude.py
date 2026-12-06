"""Two GenFI pipeline figures from the 12-06 sketch (additional_context/pipeline_figure_sketch.png).
Fig 1 (training): experiments table -> one deep-learning model per protein, phase contrast -> generated protein image.
Fig 2 (inference): phase-contrast movie -> 40 pre-trained models -> generated protein image series -> time series.
Cells are schematic shaded ovals (grey phase contrast; one colour per protein), not real images or data."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from matplotlib.colors import LinearSegmentedColormap

PC, PROT, GEN, GREY, LIGHT = "#2b2b2b", "#1b7f79", "#c4571a", "#8a8a8a", "#ececec"
FLUO = {1: "#2ca25f", 2: "#e8801a", 40: "#2a7fd1"}  # one colour per protein  # colours for the three protein channels shown
# Phase-contrast frames: three squares cut from Shirley's sketch (cell_culture_phase_input.png): a 2-cell, a 4-cell
# and a ~20-cell microcolony, i.e. the same culture early, mid and late.
import os
from PIL import Image
from scipy import ndimage as ndi
HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = np.array(Image.open(os.path.join(HERE, "cell_culture_phase_input.png")).convert("L")) / 255.
PHASE = [_SRC[89 + 15:89 + 165, x0 + 29:x0 + 179] for x0 in (45, 308, 935)]   # frame index 0, 1, 2; same 150 px window (zoom on the colony)
def _mask(img):
    return ndi.binary_dilation(ndi.binary_fill_holes(ndi.binary_dilation(img > .5, iterations=1)), iterations=1)
def phase_frame(i):
    return np.repeat(PHASE[i][..., None], 3, axis=2)
def protein_frame(i, k, seed=0):
    """Same culture shape as phase frame i; random coloured splotches of varying intensity inside the cells."""
    m = _mask(PHASE[i]); r = np.random.default_rng(1000 * k + 10 * i + seed)
    pts = np.argwhere(m); n_blobs = max(8, int(m.sum() / 22))
    f = np.zeros(m.shape)
    for p in pts[r.choice(len(pts), n_blobs, replace=False)]:
        yy, xx = np.ogrid[:m.shape[0], :m.shape[1]]
        sig = r.uniform(1.6, 3.4)
        f += r.uniform(.25, 1.0) ** 1.5 * np.exp(-((yy - p[0]) ** 2 + (xx - p[1]) ** 2) / (2 * sig ** 2))
    f = ndi.gaussian_filter(f, .8)
    f = (.22 + f / max(f.max(), 1e-6) * .85) * ndi.gaussian_filter(m.astype(float), 1.0)   # dim fill + bright splotches
    col = np.array(matplotlib.colors.to_rgb(FLUO[k]))
    return np.clip(f[..., None] * col, 0, 1)
FRAME = {1: 0, 2: 1, 3: 1, "T": 2}
def real(row_k, f):
    i = FRAME[f]
    return phase_frame(i) if row_k == "phase" else protein_frame(i, row_k)
N = 72
yy, xx = np.mgrid[0:N, 0:N] / N

def _cell(t, seed):
    r = np.random.default_rng(seed)
    cx, cy = .5 + .04 * np.sin(t * 1.3), .5 + .03 * np.cos(t * 1.1)
    rad = .26 + .035 * t
    d = np.hypot(xx - cx, (yy - cy) * 1.15)
    body = 1 / (1 + np.exp((d - rad) / .02))
    return d, rad, body, r

def phase_img(t, seed=0):
    d, rad, body, r = _cell(t, seed)
    ring = np.exp(-((d - rad) / .025) ** 2)
    halo = np.exp(-((d - rad - .05) / .03) ** 2)
    tex = .06 * np.sin(24 * xx + 3 * yy) * np.sin(19 * yy) * body
    img = .62 - .22 * body - .25 * ring + .2 * halo + tex + .015 * r.standard_normal((N, N))
    return np.clip(img, 0, 1)

def fluo_img(t, k, seed=0):
    d, rad, body, r = _cell(t, seed)
    pat = {1: np.exp(-((d - rad * .95) / .04) ** 2),            # membrane-like
           2: np.exp(-(d / (rad * .45)) ** 2),                  # nucleus-like
           40: body * (.5 + .5 * np.sin(14 * xx) * np.sin(11 * yy))}[k]  # punctate
    pat = pat * (.55 + .1 * t) + .03 * r.standard_normal((N, N))
    return np.clip(pat / max(pat.max(), 1e-6), 0, 1)

def show(ax, img, x, y, w, h, cmap="gray", ec="#555"):
    ax.imshow(img, cmap=cmap, extent=(x, x + w, y, y + h), vmin=0, vmax=1, zorder=2, interpolation="bilinear")
    ax.add_patch(Rectangle((x, y), w, h, fc="none", ec=ec, lw=1.0, zorder=3))

def fluo_cmap(k):
    return LinearSegmentedColormap.from_list("f", ["black", FLUO[k]])

def box(ax, x, y, w, h, txt, fc="white", ec=GEN, fs=11):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08", fc=fc, ec=ec, lw=1.5, zorder=2))
    ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, zorder=3)

def arrow(ax, p, q, c="#444", lw=1.6, ls="-", ms=14):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=ms, color=c, lw=lw, ls=ls, zorder=4))

def new_fig(w, h):
    fig, ax = plt.subplots(figsize=(w * .9, h * .9))
    ax.set_xlim(0, w); ax.set_ylim(0, h); ax.axis("off")
    return fig, ax

# ============ Figure 1: training ============
fig, ax = new_fig(13, 6.4)
ax.text(3.45, 5.95, "Experimental data", ha="center", fontsize=13, fontweight="bold")
ax.text(9.2, 5.95, "Train one model per protein", ha="center", fontsize=13, fontweight="bold")
cols = ["Phase\ncontrast", "Protein\n1", "Protein\n2", "…", "Protein\n40"]
rows = ["Exp. 1", "Exp. 2", "⋮", "Exp. 40"]
tick = [1, 2, None, 4]
x0, y0, cw, rh = 1.2, 1.2, .9, .7
ax.add_patch(Rectangle((x0, y0), cw, 4 * rh, fc=LIGHT, ec="none", zorder=0))
for j, c in enumerate(cols):
    ax.text(x0 + (j + .5) * cw, y0 + 4 * rh + .4, c, ha="center", va="center", fontsize=9, fontweight="bold",
            color=PC if j == 0 else PROT)
for i in range(5): ax.plot([x0, x0 + 5 * cw], [y0 + i * rh] * 2, color="#555", lw=1)
for j in range(6): ax.plot([x0 + j * cw] * 2, [y0, y0 + 4 * rh], color="#555", lw=1)
for i, r in enumerate(rows):
    yc = y0 + (3 - i + .5) * rh
    if r == "⋮":
        ax.text(x0 - .15, yc, "⋮", ha="right", va="center", fontsize=15)
        for j in range(5): ax.text(x0 + (j + .5) * cw, yc, "⋱" if j == 3 else "⋮", ha="center", va="center", fontsize=12, color=GREY)
        continue
    ax.text(x0 - .15, yc, r, ha="right", va="center", fontsize=10)
    ax.text(x0 + .5 * cw, yc, "✓", ha="center", va="center", fontsize=15, color=PC)
    ax.text(x0 + (tick[i] + .5) * cw, yc, "✓", ha="center", va="center", fontsize=15, color=PROT)
    ax.text(x0 + 3.5 * cw, yc, "⋯", ha="center", va="center", fontsize=12, color=GREY)
arrow(ax, (5.85, 2.9), (6.3, 2.9), lw=2.2, ms=18)

hdr_y = 5.25
for xc, t in [(7.35, "Phase\ncontrast"), (9.2, "Deep-learning\nmodel"), (11.0, "Generated\nfluorescent image")]:
    ax.text(xc, hdr_y, t, ha="center", va="center", fontsize=10, color=GREY)
ys = [4.45, 3.3, None, 1.65]
for k, y in zip([1, 2, None, 40], ys):
    if k is None:
        for xc in (7.35, 9.2, 11.0): ax.text(xc, 2.55, "⋮", ha="center", va="center", fontsize=16)
        continue
    show(ax, real("phase", 2), 7.0, y - .38, .76, .76)
    arrow(ax, (7.85, y), (8.3, y))
    box(ax, 8.33, y - .3, 1.75, .6, f"Model {k}")
    arrow(ax, (10.15, y), (10.55, y), c=GEN)
    show(ax, real(k, 2), 10.6, y - .38, .76, .76)
    ax.text(11.55, y, f"Protein {k}", ha="left", va="center", fontsize=10.5, color=PROT, fontweight="bold")
ax.set_xlim(0, 13.2); ax.set_ylim(0, 6.4)
fig.savefig("fig_pipeline1_training_claude.png", dpi=200, bbox_inches="tight"); fig.savefig("fig_pipeline1_training_claude.pdf", bbox_inches="tight")
plt.close(fig)

# ============ Figure 2: inference ============
fig, ax = new_fig(17.6, 10)
fw, gap = .8, .08
slots = [1, 2, None, "T"]
def strip(x, yc, kind, k=None):
    for s, sl in enumerate(slots):
        xs = x + s * (fw + gap)
        if sl is None:
            ax.text(xs + fw / 2, yc, "⋯", ha="center", va="center", fontsize=14, color=GREY); continue
        f = sl
        if kind == "phase": show(ax, real("phase", f), xs, yc - fw / 2, fw, fw)
        else: show(ax, real(k, f), xs, yc - fw / 2, fw, fw)
def tlabels(x, y):
    for s, sl in enumerate(slots):
        if sl is None: continue
        ax.text(x + s * (fw + gap) + fw / 2, y, "$t_T$" if sl == "T" else f"$t_{sl}$", ha="center", va="center", fontsize=9, color=GREY)

ax.text(2.5, 9.55, "Phase-contrast images", ha="center", fontsize=13, fontweight="bold")
ax.text(7.05, 9.55, "Pre-trained models", ha="center", fontsize=13, fontweight="bold")
ax.text(11.6, 9.55, "Generated protein images", ha="center", fontsize=13, fontweight="bold")
ax.text(15.45, 9.7, "Time series from\ngenerated images", ha="center", va="center", fontsize=13, fontweight="bold", linespacing=1.15)

xp, xg = .5, 9.4
xs0, tw, th = 14.1, 2.7, 1.0          # time-series column: left edge, panel width, panel height
rows = [(8.0, 1, "Model 1"), (6.35, 2, "Model 2"), (4.15, 40, "Model 40")]
strip(xp, 6.35, "phase"); tlabels(xp, 5.75)
arrow(ax, (xp, 5.25), (xp + 4.2, 5.25), c=GREY, lw=1.4); ax.text(xp + 2.1, 4.95, "time", ha="center", fontsize=10, color=GREY)
ax.add_patch(FancyBboxPatch((6.1, 3.55), 1.9, 5.05, boxstyle="round,pad=0.03,rounding_size=0.1", fc="#fbf3ec", ec="none", zorder=0))
arrow(ax, (5.0, 6.35), (6.05, 6.35), lw=2.2, ms=18)
rg = np.random.default_rng(5)
tt = np.linspace(0, 1, 80)
curves = {1: lambda t: .5 + .3 * np.sin(2 * np.pi * (t * 1.5)),
          2: lambda t: .3 + .5 * np.exp(-((t - .6) / .2) ** 2),
          40: lambda t: .65 - .4 * t + .15 * np.sin(2 * np.pi * (t * 3))}
for y, k, name in rows:
    box(ax, 6.2, y - .32, 1.7, .64, name)
    ax.text(xg, y + .55, f"Protein {k}", ha="left", fontsize=10.5, color=PROT, fontweight="bold")
    arrow(ax, (8.05, y), (xg - .25, y), c=GEN, lw=1.8)
    strip(xg, y, "fluo", k)
    # generated time series for this protein, stacked like the image strips
    arrow(ax, (13.1, y), (xs0 - .25, y), c="#444", lw=1.8)
    yb = y - th / 2
    ax.plot([xs0, xs0], [yb, yb + th], color="#555", lw=1.2); ax.plot([xs0, xs0 + tw], [yb, yb], color="#555", lw=1.2)
    ax.plot(xs0 + tt * tw, yb + .08 + th * .8 * (curves[k](tt) + .02 * rg.standard_normal(80)), color=FLUO[k], lw=2)
    ax.text(xs0, y + .55, f"Protein {k}", ha="left", fontsize=10.5, color=PROT, fontweight="bold")
ax.text(7.05, 5.25, "⋮", ha="center", va="center", fontsize=18)
ax.text(xg + 2.2, 5.25, "⋮", ha="center", va="center", fontsize=18)
ax.text(xs0 + tw / 2, 5.25, "⋮", ha="center", va="center", fontsize=18)
tlabels(xg, 3.55)
xe = xg + len(slots) * (fw + gap) - gap
arrow(ax, (xg, 3.27), (xe, 3.27), c=GREY, lw=1.4); ax.text(xe + .12, 3.27, "time", ha="left", va="center", fontsize=10, color=GREY)
ax.text(xs0 + tw / 2, 3.27, "time", ha="center", va="center", fontsize=10, color=GREY)
ax.set_xlim(0, 17.6); ax.set_ylim(2.9, 10)
fig.savefig("fig_pipeline2_inference_claude.png", dpi=200, bbox_inches="tight"); fig.savefig("fig_pipeline2_inference_claude.pdf", bbox_inches="tight")
