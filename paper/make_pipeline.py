"""Flowchart of the Scrap Shells pipeline, with one real run (Metro, smoothed 4x cap) at every stage.

    ~/miniconda3/envs/scrapshell/bin/python paper/make_pipeline.py     # from the repository root

Writes paper/figures/pipeline.pdf and pipeline.png.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "paper"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import shapely  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Patch  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection  # noqa: E402
from shapely.geometry import Polygon  # noqa: E402

import make_figures as mf  # noqa: E402
from matching.fit import _pieces, centered, inner_fit_region, load_deposit, model_panels, rotate  # noqa: E402
from sizing.footprint import WEB_DATA, _read  # noqa: E402
from stock.model_ref import decode_array  # noqa: E402

RUN = mf.RUN
OUT = mf.OUT
BLUE = "C0"                      # Scrap Shells steps
INK = "black"                    # PH-CPF steps
REGION_COLORS = ["0.75", "#4c78c8", "#59a14f", "#d9534f"]     # planar, elliptic, parabolic, hyperbolic
PLANARITY = LinearSegmentedColormap.from_list("cream_crimson", ["#fff6d5", "#f2b56b", "#c2185b", "#7a0a2e"])


# --- geometry -------------------------------------------------------------------------------------

def polys_from(V, D, idx):
    starts = np.concatenate([[0], np.cumsum(D)])
    return [V[idx[a:b]] for a, b in zip(starts[:-1], starts[1:])]


def view_dir():
    e, a = np.radians(mf.VIEW["elev"]), np.radians(mf.VIEW["azim"])
    return np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])


def facing(tris):
    """Faces turned towards the camera (the side most faces show)."""
    n = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    s = n @ view_dir()
    return s > 0 if (s > 0).sum() >= (s < 0).sum() else s < 0


def farthest_points(P, k, seed=0):
    rng = np.random.default_rng(seed)
    chosen = [int(rng.integers(len(P)))]
    d = np.linalg.norm(P - P[chosen[0]], axis=1)
    for _ in range(k - 1):
        i = int(np.argmax(d))
        chosen.append(i)
        d = np.minimum(d, np.linalg.norm(P - P[i], axis=1))
    return np.array(chosen)


def render(polys, facecolors, pts, edgecolor="none", linewidth=0.0, lines=None, line_color="k",
           line_width=0.4, points=None, point_colors=None, dpi=600, size=3.0):
    """Off-screen 3D render cropped to its content; lines and points are drawn over the surface."""
    fig = plt.figure(figsize=(size, size))
    ax = fig.add_axes([0, 0, 1, 1], projection="3d")
    ax.computed_zorder = False
    ax.add_collection3d(Poly3DCollection(polys, facecolors=facecolors, edgecolors=edgecolor,
                                         linewidths=linewidth))
    if lines is not None and len(lines):
        ax.add_collection3d(Line3DCollection(lines, colors=line_color, linewidths=line_width))
    if points is not None and len(points):
        ax.scatter(points[:, 0], points[:, 1], points[:, 2], c=point_colors, s=10, depthshade=False,
                   edgecolors="white", linewidths=0.3)
    mf.setup_3d(ax, pts, zoom=1.0)
    fig.canvas.draw()
    img = np.asarray(fig.canvas.buffer_rgba()).copy()
    plt.close(fig)
    mask = img[..., :3].min(axis=2) < 250
    ys, xs = np.nonzero(mask)
    return img[max(ys.min() - 4, 0):ys.max() + 4, max(xs.min() - 4, 0):xs.max() + 4]


def show(ax, img):
    ax.imshow(img, interpolation="lanczos")
    ax.set_axis_off()


def flat_axes(ax, polys):
    allp = np.vstack(polys)
    pad = 0.04 * np.ptp(allp, axis=0).max()
    ax.set_xlim(allp[:, 0].min() - pad, allp[:, 0].max() + pad)
    ax.set_ylim(allp[:, 1].min() - pad, allp[:, 1].max() + pad)
    ax.set_aspect("equal")
    ax.set_axis_off()


# --- the figure -----------------------------------------------------------------------------------

def main():
    data = _read(RUN, WEB_DATA)
    st = data["stages"]
    surf, area, panels = mf.run_geometry(RUN)
    s = surf.meters_per_unit
    X, T = surf.vertices, surf.faces
    tris = X[T]
    cent = tris.mean(axis=1)
    front = facing(tris)
    shade = mf.shade

    assign = json.loads((ROOT / "results" / "matching" / f"{RUN}.json").read_text())
    used = [a for a in assign["assignment"] if a["scrap"] >= 0]
    scraps = load_deposit()["scraps"]
    flat = model_panels(RUN)
    fam_of_panel = {a["panel"]: scraps[a["scrap"]]["family"] for a in used}

    fig = plt.figure(figsize=(7.0, 6.0))
    gs = fig.add_gridspec(3, 4, left=0.01, right=0.95, top=0.95, bottom=0.07, wspace=0.18, hspace=0.42)
    axes = {}

    def panel(key, r, c, title, sub, ours=False):
        ax = fig.add_subplot(gs[r, c])
        ax.set_title(title, fontsize=8, color=BLUE if ours else INK, fontweight="bold", pad=3)
        ax.text(0.5, -0.04, sub, transform=ax.transAxes, ha="center", va="top", fontsize=6.5,
                color="0.25")
        axes[key] = ax
        return ax

    # 1 target surface
    ax = panel(1, 0, 0, "1  Target surface", f"Metro, {len(T)} triangles, 15 m span")
    show(ax, render(tris, shade(["0.82"] * len(tris), tris), X))

    # 2 curvature regions
    region = decode_array(st["curvature"]["region"]).ravel().astype(int)
    ax = panel(2, 0, 1, "2  Curvature", "blue dome, green cylinder, red saddle")
    show(ax, render(tris, shade([REGION_COLORS[r] for r in region], tris, 0.3), X))

    # 3 footprints (sizing ellipses) on a spread-out sample of faces
    a1 = decode_array(st["guide"]["axis1"]) * s
    a2 = decode_array(st["guide"]["axis2"]) * s
    n = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    edges = np.sort(np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1)
    uniq, counts = np.unique(edges, axis=0, return_counts=True)
    bverts = X[np.unique(uniq[counts == 1])]
    major = np.maximum(np.linalg.norm(a1, axis=1), np.linalg.norm(a2, axis=1))
    dist_b = np.min(np.linalg.norm(cent[:, None, :] - bverts[None], axis=2), axis=1)
    cand = np.nonzero(front & (dist_b > 1.1 * major))[0]
    pick = cand[farthest_points(cent[cand], 32)]
    t = np.linspace(0, 2 * np.pi, 40)
    ell = [cent[f] + 0.02 * n[f] * np.sign(n[f] @ view_dir()) + np.outer(np.cos(t), a1[f])
           + np.outer(np.sin(t), a2[f]) for f in pick]
    ax = panel(3, 0, 2, "3  Footprints", "flat panel stays within $\\delta/2$")
    show(ax, render(tris, shade(["0.86"] * len(tris), tris), X, lines=ell, line_color="#c0392b",
                    line_width=0.6))

    # 4 size field (ours)
    norm = Normalize(vmin=0.1, vmax=0.8)
    ax = panel(4, 0, 3, "4  Size field $\\eta_f$", "smoothed target area, 0.1–0.8 m²", ours=True)
    show(ax, render(tris, shade(plt.get_cmap("viridis")(norm(area)), tris, 0.25), X))

    # 5 coordinate power field with singularities
    U = decode_array(st["field"]["frames"][-1]["U"]) * s
    Vv = decode_array(st["field"]["frames"][-1]["V"]) * s
    fsel = np.nonzero(front)[0][::2]
    lift = 0.02 * n * np.sign(n @ view_dir())[:, None]
    segs = [np.array([cent[f] + lift[f] - w[f] / 2, cent[f] + lift[f] + w[f] / 2]) for f in fsel for w in (U, Vv)]
    sv = decode_array(st["field"]["sing"]["v"]).ravel().astype(int)
    si = decode_array(st["field"]["sing"]["idx"]).ravel()
    ax = panel(5, 1, 3, "5  Power field", f"$U, V$ per face; {len(sv)} singularities")
    show(ax, render(tris, shade(["0.9"] * len(tris), tris), X, lines=segs, line_color="0.2", line_width=0.25,
                    points=X[sv], point_colors=["#f28e2b" if k > 0 else "#4e79a7" for k in si]))

    # 6 isoline triangle mesh
    Pv = decode_array(st["primal"]["V"]) * s
    prim = polys_from(Pv, decode_array(st["primal"]["D"]).ravel().astype(int),
                      decode_array(st["primal"]["idx"]).ravel().astype(int))
    ax = panel(6, 1, 2, "6  Isoline mesh", f"seamless param., {len(prim)} faces")
    show(ax, render(prim, shade(["0.93"] * len(prim), prim), X, edgecolor="0.25", linewidth=0.25))

    # 7 hexagonal dual, before planarization
    Dv = decode_array(st["dual"]["V"]) * s
    D = decode_array(st["dual"]["D"]).ravel().astype(int)
    idx = decode_array(st["dual"]["idx"]).ravel().astype(int)
    dual = polys_from(Dv, D, idx)
    pl0 = decode_array(st["dual"]["planarity"]).ravel()
    pnorm = Normalize(0, 1)
    ax = panel(7, 1, 1, "7  Hexagonal dual", f"{len(dual)} panels, up to {pl0.max():.1f}% non-planar")
    show(ax, render(dual, shade(PLANARITY(pnorm(pl0)), dual, 0.2), X, edgecolor="0.3", linewidth=0.2))

    # 8 planarized
    pl1 = decode_array(st["planar"]["frames"][-1]["planarity"]).ravel()
    ax = panel(8, 1, 0, "8  Planarize", f"every panel within {pl1.max():.2f}%")
    show(ax, render(panels, shade(PLANARITY(pnorm(pl1)), panels, 0.2), X, edgecolor="0.3", linewidth=0.2))

    # 9 stock (input)
    rng = np.random.default_rng(3)
    sample = [scraps[i] for i in rng.choice(len(scraps), 70, replace=False)]
    polys = [np.array(sc["polygon"]) for sc in sample]
    placed = mf.shelf(polys, width=1.1 * np.sqrt(sum(np.ptp(q[:, 0]) * np.ptp(q[:, 1]) for q in polys)), gap=0.1)
    ax = panel(9, 2, 0, "9  Stock", f"{len(scraps)} scraps, 4 families (sample)", ours=True)
    ax.add_collection(PolyCollection(placed, facecolors=[mf.FAM_COLOR[sc["family"]] for sc in sample],
                                     edgecolors="white", linewidths=0.2))
    flat_axes(ax, placed)

    # 10 fit test for one pair: a tight fit in a remnant
    def tightness(a):
        return shapely.Polygon(flat[a["panel"]]).area / scraps[a["scrap"]]["area"]
    def free_share(b):
        Sb = Polygon(np.array(scraps[b["scrap"]]["polygon"]))
        return inner_fit_region(Sb, rotate(centered(flat[b["panel"]]), b["angle"])).area / Sb.area
    rem = [b for b in used if scraps[b["scrap"]]["family"] == "remnant" and scraps[b["scrap"]]["nVertices"] >= 6]
    a = min(rem, key=lambda b: abs(free_share(b) - 0.12))
    S = np.array(scraps[a["scrap"]]["polygon"])
    Sp = Polygon(S)
    Pr = rotate(centered(flat[a["panel"]]), a["angle"])
    E = np.asarray(Sp.exterior.coords)
    hulls = []
    for Q in _pieces(Pr):
        pts = np.concatenate([E[:-1, None, :] - Q[None], E[1:, None, :] - Q[None]], axis=1)
        hulls.append(shapely.convex_hull(shapely.multipoints(pts)))
    swept = shapely.union_all(np.concatenate(hulls)).intersection(Sp)
    feas = inner_fit_region(Sp, Pr)
    ax = panel(10, 2, 1, "10  Fit test", "free positions $F_\\theta$ = scrap − swept band", ours=True)
    ax.add_patch(plt.Polygon(S, closed=True, facecolor=to_rgb(mf.FAM_COLOR["remnant"]) + (0.18,),
                             edgecolor=mf.FAM_COLOR["remnant"], linewidth=0.8))
    for g in getattr(swept, "geoms", [swept]):
        if g.geom_type == "Polygon" and not g.is_empty:
            ax.add_patch(plt.Polygon(np.asarray(g.exterior.coords), closed=True, facecolor="#e15759",
                                     alpha=0.35, edgecolor="none"))
    for g in getattr(feas, "geoms", [feas]):
        if g.geom_type == "Polygon" and not g.is_empty:
            ax.add_patch(plt.Polygon(np.asarray(g.exterior.coords), closed=True, facecolor="#59a14f",
                                     edgecolor="#2f6b2a", linewidth=0.6))
    tpos = np.array(a["t"])
    ax.add_patch(plt.Polygon(Pr + tpos, closed=True, facecolor="none", edgecolor="k", linewidth=0.9))
    ax.plot(*tpos, "o", color="k", ms=2.5)
    flat_axes(ax, [S, Pr + tpos])
    ax.legend([Patch(facecolor="#e15759", alpha=0.35), Patch(facecolor="#59a14f"), Patch(facecolor="none", edgecolor="k")],
              ["panel would hit edge", "$F_\\theta$: panel fits", "placed panel (dot: reference)"], loc="lower center",
              bbox_to_anchor=(0.5, 0.98), ncol=1, fontsize=5.5, frameon=False, handlelength=0.8,
              borderaxespad=0.0, labelspacing=0.2)
    ax.set_title("10  Fit test", fontsize=8, color=BLUE, fontweight="bold", pad=26)

    # 11 assignment: panels in their scraps
    by_size = sorted(used, key=lambda b: scraps[b["scrap"]]["area"])
    picks = [by_size[i] for i in np.linspace(len(by_size) * 0.2, len(by_size) - 1, 6).round().astype(int)]
    Ss = [np.array(scraps[b["scrap"]]["polygon"]) for b in picks]
    Ps = [rotate(centered(flat[b["panel"]]), b["angle"]) + np.array(b["t"]) for b in picks]
    moved = mf.shelf(Ss, width=3.4, gap=0.15)
    shifts = [m[0] - q[0] for m, q in zip(moved, Ss)]
    fams = [scraps[b["scrap"]]["family"] for b in picks]
    ax = panel(11, 2, 2, "11  Assignment",
               f"{assign['summary']['assigned']}/{assign['summary']['nPanels']} panels fit, "
               f"{100 * assign['summary']['utilization']:.0f}% used", ours=True)
    ax.add_collection(PolyCollection(moved, facecolors=[to_rgb(mf.FAM_COLOR[f]) + (0.3,) for f in fams],
                                     edgecolors=[mf.FAM_COLOR[f] for f in fams], linewidths=0.6))
    ax.add_collection(PolyCollection([P + d for P, d in zip(Ps, shifts)], facecolors="0.25", edgecolors="k",
                                     linewidths=0.4))
    flat_axes(ax, moved)

    # 12 the shell
    cols = [mf.FAM_COLOR.get(fam_of_panel.get(i), "0.6") for i in range(len(panels))]
    ax = panel(12, 2, 3, "12  Shell", "each panel coloured by its scrap's family", ours=True)
    show(ax, render(panels, shade(cols, panels), X, edgecolor="k", linewidth=0.15))

    # arrows: row 1 left to right, row 2 right to left, row 3 left to right
    def box(k):
        return axes[k].get_position()

    def arrow(p, q, dashed=False, color="0.35", rad=0.0):
        fig.add_artist(FancyArrowPatch(p, q, transform=fig.transFigure, arrowstyle="-|>", mutation_scale=9,
                                       color=color, linewidth=1.0, linestyle="--" if dashed else "-",
                                       connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0))

    def right_to_left(a, b):
        A, B = box(a), box(b)
        y = (A.y0 + A.y1) / 2
        arrow((A.x1 + 0.002, y), (B.x0 - 0.002, y)) if A.x0 < B.x0 else arrow((A.x0 - 0.002, y), (B.x1 + 0.002, y))

    for a_, b_ in [(1, 2), (2, 3), (3, 4), (5, 6), (6, 7), (7, 8), (9, 10), (10, 11), (11, 12)]:
        right_to_left(a_, b_)
    A, B = box(4), box(5)
    arrow(((A.x0 + A.x1) / 2, A.y0 - 0.035), ((B.x0 + B.x1) / 2, B.y1 + 0.03))
    A, B = box(8), box(10)
    arrow(((A.x0 + A.x1) / 2 + 0.03, A.y0 - 0.035), (B.x0 + 0.01, B.y1 + 0.045), rad=0.25)
    # pending links: stock -> size field (capacities, OT), assignment -> size field (feedback)
    A, B = box(12), box(4)
    x = 0.975
    fig.add_artist(plt.Line2D([A.x1 + 0.004, x, x], [(A.y0 + A.y1) / 2, (A.y0 + A.y1) / 2, (B.y0 + B.y1) / 2],
                              transform=fig.transFigure, color=BLUE, linestyle="--", linewidth=1.0))
    arrow((x, (B.y0 + B.y1) / 2), (B.x1 + 0.004, (B.y0 + B.y1) / 2), dashed=True, color=BLUE)
    fig.text(x + 0.012, 0.5, "pending: stock → $\\eta_f$ by transport; shrink $\\eta_f$ where panels miss",
             rotation=90, ha="center", va="center", fontsize=6, color=BLUE)

    fig.text(0.5, 0.012, "black: PH-CPF (our reproduction)    blue: Scrap Shells    dashed: in progress",
             ha="center", fontsize=6.5, color="0.3")
    fig.savefig(OUT / "pipeline.pdf")
    fig.savefig(OUT / "pipeline.png", dpi=200)
    plt.close(fig)
    print("wrote", OUT / "pipeline.pdf")


if __name__ == "__main__":
    main()
