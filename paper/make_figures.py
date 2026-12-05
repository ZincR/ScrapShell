"""Figures for the paper, in plain matplotlib style.

    ~/miniconda3/envs/scrapshell/bin/python paper/make_figures.py     # from the repository root

Writes paper/figures/hero.pdf (one Metro run from scrap to shell), paper/figures/stock.pdf (the
deposit) and paper/figures/sizes.pdf (baseline against per-face cap, coloured by panel area).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import LogNorm, Normalize, to_rgb  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: E402

from matching.fit import centered, load_deposit, model_panels, rotate  # noqa: E402
from sizing.footprint import WEB_DATA, _read, footprint, load_surface, run_eta  # noqa: E402
from stock.model_ref import decode_array, load_model_ref  # noqa: E402
from stock.place import placement  # noqa: E402

OUT = ROOT / "paper" / "figures"
RUN = "metro_eta_4x_smooth"
FAMILIES = ["remnant", "shard", "blob", "board"]
FAM_COLOR = {f: f"C{i}" for i, f in enumerate(FAMILIES)}
VIEW = dict(elev=25, azim=-120)
LIGHT = np.array([0.3, -0.5, 0.8]) / np.linalg.norm([0.3, -0.5, 0.8])

plt.style.use("default")
plt.rcParams.update({
    "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 7, "pdf.fonttype": 42, "savefig.dpi": 300,
})


# --- data ----------------------------------------------------------------------------------------

def run_geometry(run: str):
    """Input surface (meters), per-face footprint panel area, and planarized 3D panels (meters)."""
    data = _read(run, WEB_DATA)
    st = data["stages"]
    surf = load_surface(run)
    fp = footprint(surf, data["params"]["delta"], run_eta(data))
    V = decode_array(st["planar"]["frames"][-1]["V"]) * surf.meters_per_unit
    deg = decode_array(st["dual"]["D"]).ravel()
    idx = decode_array(st["dual"]["idx"]).ravel()
    starts = np.concatenate([[0], np.cumsum(deg)])
    panels = [V[idx[a:b]] for a, b in zip(starts[:-1], starts[1:])]
    return surf, fp.panel_area(), panels


def polygon_area3d(P: np.ndarray) -> float:
    c = P.mean(axis=0)
    return 0.5 * np.linalg.norm(sum(np.cross(P[i] - c, P[(i + 1) % len(P)] - c) for i in range(len(P))))


def shade(colors, polys, strength=0.45):
    out = []
    for col, P in zip(colors, polys):
        c = P.mean(axis=0)
        n = sum(np.cross(P[i] - c, P[(i + 1) % len(P)] - c) for i in range(len(P)))
        n = n / (np.linalg.norm(n) + 1e-12)
        k = (1 - strength) + strength * abs(float(n @ LIGHT))
        out.append(tuple(np.clip(np.array(to_rgb(col)[:3]) * k, 0, 1)))
    return out


def setup_3d(ax, pts, zoom=1.0):
    lo, hi = pts.min(axis=0), pts.max(axis=0)
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    ax.set_zlim(lo[2], hi[2])
    ax.set_box_aspect(hi - lo, zoom=zoom)
    ax.view_init(**VIEW)
    ax.set_axis_off()



def render3d(polys, facecolors, pts, edgecolor="none", linewidth=0.0, dpi=600, size=3.0):
    """Render polygons in 3D off-screen and return the image cropped to its content (RGBA)."""
    fig = plt.figure(figsize=(size, size))
    ax = fig.add_axes([0, 0, 1, 1], projection="3d")
    ax.add_collection3d(Poly3DCollection(polys, facecolors=facecolors, edgecolors=edgecolor,
                                         linewidths=linewidth))
    setup_3d(ax, pts, zoom=1.0)
    fig.canvas.draw()
    img = np.asarray(fig.canvas.buffer_rgba()).copy()
    plt.close(fig)
    mask = img[..., :3].min(axis=2) < 250
    ys, xs = np.nonzero(mask)
    pad = 4
    img = img[max(ys.min() - pad, 0):ys.max() + pad, max(xs.min() - pad, 0):xs.max() + pad]
    return img


def show_image(ax, img):
    ax.imshow(img, interpolation="lanczos")
    ax.set_axis_off()

def shelf(polys, width, gap):
    """Place polygons left to right in rows of at most `width`, tallest first; returns moved copies."""
    order = np.argsort([-(p[:, 1].max() - p[:, 1].min()) for p in polys])
    out, x, y, row_h = [None] * len(polys), 0.0, 0.0, 0.0
    for i in order:
        p = polys[i]
        w, h = np.ptp(p[:, 0]), np.ptp(p[:, 1])
        if x > 0 and x + w > width:
            x, y, row_h = 0.0, y - row_h - gap, 0.0
        out[i] = p - [p[:, 0].min(), p[:, 1].max()] + [x, y]
        x += w + gap
        row_h = max(row_h, h)
    return out


# --- figures -------------------------------------------------------------------------------------

def hero():
    surf, area, panels = run_geometry(RUN)
    assign = json.loads((ROOT / "results" / "matching" / f"{RUN}.json").read_text())
    summary = assign["summary"]
    scraps = load_deposit()["scraps"]
    flat = model_panels(RUN)
    used = [a for a in assign["assignment"] if a["scrap"] >= 0]
    fam_of_panel = {a["panel"]: scraps[a["scrap"]]["family"] for a in used}

    fig = plt.figure(figsize=(7.0, 2.3))
    gs = fig.add_gridspec(1, 4, width_ratios=[0.95, 1.2, 0.95, 1.2], wspace=0.05,
                          left=0.01, right=0.99, top=0.9, bottom=0.17)

    # (a) the scraps the shell uses, to scale
    ax = fig.add_subplot(gs[0])
    polys = [np.array(scraps[a["scrap"]]["polygon"]) for a in used]
    width = 1.1 * np.sqrt(sum(np.ptp(q[:, 0]) * np.ptp(q[:, 1]) for q in polys))
    placed = shelf(polys, width=width, gap=0.1)
    ax.add_collection(PolyCollection(placed, facecolors=[FAM_COLOR[scraps[a["scrap"]]["family"]] for a in used],
                                     edgecolors="white", linewidths=0.2))
    allp = np.vstack(placed)
    ax.set_xlim(allp[:, 0].min() - 0.1, allp[:, 0].max() + 0.1)
    ax.set_ylim(allp[:, 1].min() - 0.1, allp[:, 1].max() + 0.1)
    ax.set_aspect("equal")
    ax.set_xticks(np.arange(0, width, 4))
    ax.set_yticks([])
    ax.set_xlabel("m", labelpad=0)
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    ax.set_title(f"(a) {len(used)} scraps")
    handles = [plt.Rectangle((0, 0), 1, 1, color=FAM_COLOR[f]) for f in FAMILIES]
    fig.legend(handles, FAMILIES, loc="lower center", ncol=2, frameon=False, handlelength=0.9,
               columnspacing=1.0, bbox_to_anchor=(0.875, 0.0))

    # (b) size field on the surface
    ax = fig.add_subplot(gs[1])
    tris = surf.vertices[surf.faces]
    norm = Normalize(vmin=0.1, vmax=0.8)
    cmap = plt.get_cmap("viridis")
    show_image(ax, render3d(tris, shade(cmap(norm(area)), tris, 0.25), surf.vertices))
    ax.set_title("(b) target panel area")
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cax = ax.inset_axes([0.2, -0.06, 0.6, 0.045])
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_label("m$^2$", labelpad=1)
    cb.ax.tick_params(labelsize=6, pad=1)
    cb.set_ticks([0.2, 0.4, 0.6, 0.8])

    # (c) panels inside their scraps: a sample across sizes
    ax = fig.add_subplot(gs[2])
    by_size = sorted(used, key=lambda a: scraps[a["scrap"]]["area"])
    pick = [by_size[i] for i in np.linspace(0, len(by_size) - 1, 12).round().astype(int)]
    scrap_polys, panel_polys = [], []
    for a in pick:
        S = np.array(scraps[a["scrap"]]["polygon"])
        P = rotate(centered(flat[a["panel"]]), a["angle"]) + np.array(a["t"])
        scrap_polys.append(S)
        panel_polys.append(P)
    moved = shelf(scrap_polys, width=3.6, gap=0.15)
    shifts = [m[0] - s[0] for m, s in zip(moved, scrap_polys)]
    ax.add_collection(PolyCollection(moved, facecolors=[FAM_COLOR[scraps[a["scrap"]]["family"]] for a in pick],
                                     alpha=0.35, edgecolors=[FAM_COLOR[scraps[a["scrap"]]["family"]] for a in pick],
                                     linewidths=0.6))
    ax.add_collection(PolyCollection([P + d for P, d in zip(panel_polys, shifts)], facecolors="0.25",
                                     edgecolors="k", linewidths=0.4))
    allp = np.vstack(moved)
    ax.set_xlim(allp[:, 0].min() - 0.05, allp[:, 0].max() + 0.05)
    ax.set_ylim(allp[:, 1].min() - 0.05, allp[:, 1].max() + 0.05)
    ax.set_aspect("equal")
    ax.set_xticks([0, 1, 2, 3])
    ax.set_yticks([])
    ax.set_xlabel("m", labelpad=0)
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    ax.set_title("(c) panels in their scraps")

    # (d) the shell, panels coloured by the family of their scrap
    ax = fig.add_subplot(gs[3])
    cols = [FAM_COLOR.get(fam_of_panel.get(i), "0.6") for i in range(len(panels))]
    show_image(ax, render3d(panels, shade(cols, panels), surf.vertices, "k", 0.15))
    ax.set_title(f"(d) shell, {len(panels)} panels")

    fig.savefig(OUT / "hero.pdf")
    fig.savefig(OUT / "hero.png", dpi=200)
    plt.close(fig)
    print("hero:", summary["assigned"], "of", summary["nPanels"], "assigned")


def stock():
    dep = load_deposit()
    per_family = 10
    gap, row_gap = 0.12, 0.3
    rows = []
    for fam in FAMILIES:
        sc = sorted((s for s in dep["scraps"] if s["family"] == fam), key=lambda s: s["size"])
        pick = np.linspace(0, len(sc) - 1, per_family).round().astype(int)
        rows.append((fam, [np.array(sc[i]["polygon"]) for i in pick], FAM_COLOR[fam]))
    panels, names = [], []
    for m in ["metro", "intersection", "six_s0", "vase", "sphere2con_s0", "c_s0"]:
        ref = load_model_ref(m)
        k = int(np.argmin(np.abs(ref.panel_areas - np.median(ref.panel_areas))))
        panels.append(ref.panels[k] * placement(m).meters_per_unit)
        names.append({"Sphere with cones": "Sphere", "Intersection": "Inters."}.get(ref.label, ref.label))
    rows.append(("baseline\npanel", panels, "0.35"))

    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    y, yt, yl, width = 0.0, [], [], 0.0
    for label, polys, color in rows:
        h = max(np.ptp(p[:, 1]) for p in polys)
        y -= h
        x, verts = 0.0, []
        for j, p in enumerate(polys):
            w = np.ptp(p[:, 0])
            slot = max(w, 1.15) if label.startswith("baseline") else w
            verts.append(p - [p[:, 0].min(), p[:, 1].min()] + [x + (slot - w) / 2, y])
            if label.startswith("baseline"):
                ax.text(x + slot / 2, y - 0.06, names[j], ha="center", va="top", fontsize=6)
            x += slot + gap
        width = max(width, x)
        ax.add_collection(PolyCollection(verts, facecolors=color, edgecolors="white", linewidths=0.3))
        yt.append(y + h / 2)
        yl.append(label)
        y -= row_gap
    ax.set_yticks(yt, yl)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(-0.1, width)
    ax.set_ylim(y - 0.05, 0.1)
    ax.set_aspect("equal")
    ax.set_xlabel("m")
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    fig.tight_layout(pad=0.3)
    fig.savefig(OUT / "stock.pdf", bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)


def sizes():
    fig = plt.figure(figsize=(3.4, 1.75))
    runs = [("metro", "(a) one $\\eta$"), (RUN, "(b) smoothed $4\\eta$")]
    geo = [run_geometry(r) for r, _ in runs]
    areas = [np.array([polygon_area3d(P) for P in g[2]]) for g in geo]
    norm = Normalize(vmin=0.1, vmax=0.8)
    cmap = plt.get_cmap("viridis")
    for k, ((run, title), (surf, _, panels), a) in enumerate(zip(runs, geo, areas)):
        ax = fig.add_axes([0.0 + 0.4 * k, 0.02, 0.38, 0.74])
        show_image(ax, render3d(panels, shade(cmap(norm(a)), panels, 0.25), surf.vertices, "k", 0.12))
        ax.set_title(f"{title}\n{len(panels)} panels", pad=2)
    cax = fig.add_axes([0.83, 0.12, 0.025, 0.62])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_ticks([0.2, 0.4, 0.6, 0.8])
    cb.set_label("panel area (m$^2$)")
    fig.savefig(OUT / "sizes.pdf", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(OUT / "sizes.png", dpi=200, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)


if __name__ == "__main__":
    which = sys.argv[1:] or ["hero", "stock", "sizes"]
    for name in which:
        globals()[name]()
