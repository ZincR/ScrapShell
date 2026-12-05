"""The two measurements in docs/course.md.

Usage (repo root, scrapshell env):  python scripts/course_checks.py

1. Area-only bound. Give each panel, largest first, the smallest unused scrap with at least its
   area. Each panel's feasible scraps are nested (every scrap large enough for a bigger panel is
   large enough for a smaller one), so this monotone choice is optimal for the area-only problem.
   Compared with the exact fit test and assignment in results/matching/<run>.json, which
   `python -m matching.assign <run>` writes (results/ is git-ignored).
2. Smoothing reach. sizing.eta.smooth_log takes explicit Laplacian steps over the face adjacency.
   Diffuse a unit impulse from 40 random faces with the same step and report the median RMS
   distance, in meters at the deposit's 15 m span, between the impulse's face and where its weight
   ends up.
"""
from __future__ import annotations

import bisect
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from shapely.geometry import Polygon  # noqa: E402

from matching.fit import load_deposit, model_panels  # noqa: E402
from sizing.eta import face_adjacency  # noqa: E402
from sizing.footprint import load_surface  # noqa: E402

RUNS = ["metro", "metro_eta_ramp", "metro_eta_4x_smooth_a2", "metro_eta_4x_smooth", "metro_eta_4x_delta"]
MODELS = ["metro", "intersection", "vase", "sphere2con_s0"]
STEPS = (100, 400)


def area_bound(panel_area: np.ndarray, scrap_area: np.ndarray) -> tuple[float, float]:
    """(fit rate, utilization) when a panel fits any unused scrap with at least its area."""
    avail = sorted(scrap_area)
    placed, used = [], []
    for a in sorted(panel_area, reverse=True):
        k = bisect.bisect_left(avail, a)
        if k < len(avail):
            placed.append(a)
            used.append(avail.pop(k))
    return len(placed) / len(panel_area), (sum(placed) / sum(used) if used else 0.0)


def smoothing_reach(model: str, steps=STEPS, n_sources: int = 40, lam: float = 0.5) -> dict:
    s = load_surface(model)
    adj = face_adjacency(s.faces)
    n = s.n_faces
    deg = np.maximum(np.bincount(adj.ravel(), minlength=n), 1)
    C = s.centroids
    sources = np.random.default_rng(0).choice(n, n_sources, replace=False)
    reach = {}
    for k in steps:
        rms = []
        for f in sources:
            w = np.zeros(n)
            w[f] = 1.0
            for _ in range(k):          # the step of sizing.eta.smooth_log, on values instead of logs
                total = np.bincount(adj[:, 0], w[adj[:, 1]], n) + np.bincount(adj[:, 1], w[adj[:, 0]], n)
                w = (1 - lam) * w + lam * total / deg
            w /= w.sum()
            rms.append(np.sqrt((w * np.linalg.norm(C - C[f], axis=1) ** 2).sum()))
        reach[k] = float(np.median(rms))
    spacing = np.linalg.norm(C[adj[:, 0]] - C[adj[:, 1]], axis=1)
    return {"faces": n, "spacing": float(np.median(spacing)), "reach": reach}


def main() -> int:
    scrap_area = np.array([s["area"] for s in load_deposit()["scraps"]])
    print("| Run | Panels | Fit rate, area only | Fit rate, exact | Utilization, area only | Utilization, exact |")
    print("| --- | ---: | ---: | ---: | ---: | ---: |")
    for run in RUNS:
        path = ROOT / "results" / "matching" / f"{run}.json"
        if not path.exists():
            print(f"| {run} | missing {path.relative_to(ROOT)}: run python -m matching.assign {run} |")
            continue
        exact = json.loads(path.read_text())["summary"]
        panel_area = np.array([Polygon(P).area for P in model_panels(run)])
        fit, util = area_bound(panel_area, scrap_area)
        print(f"| {run} | {len(panel_area)} | {fit:.0%} | {exact['fitRate']:.0%} | {util:.1%} | {exact['utilization']:.1%} |")
    print()
    print("| Model | Faces | Centroid spacing | " + " | ".join(f"{k} steps" for k in STEPS) + " |")
    print("| --- | ---: | ---: | " + " | ".join("---:" for _ in STEPS) + " |")
    for model in MODELS:
        r = smoothing_reach(model)
        print(f"| {model} | {r['faces']} | {r['spacing']:.2f} m | " + " | ".join(f"{r['reach'][k]:.2f} m" for k in STEPS) + " |")
    return 0


if __name__ == "__main__":
    sys.exit(main())
