# Sizing and matching

The Python code of the stock-driven extension beyond the stock itself.
[sizing/](../sizing/) turns curvature and a target panel size into PH-CPF's per-face cap η, and
[matching/](../matching/) decides which panel is cut from which scrap. This doc covers the commands,
the math each module implements, the output files, and how to reproduce the numbers in
[plan.md](plan.md) and [progress.md](progress.md).

For why the extension works this way, see [plan.md](plan.md) (Phase 1, items 2–4; Phase 2, items
5–6). For the stock, see [stock.md](stock.md); for how the two steps relate to the course's optimal
transport lecture, see [course.md](course.md).

## In short

- **[sizing/footprint.py](../sizing/footprint.py)** computes the panel PH-CPF aims for on each face,
  for one η or one per face. It reads the curvatures back from the viewer data, so no MATLAB run is
  needed.
- **[sizing/eta.py](../sizing/eta.py)** writes per-face η files for
  [matlab/run_phcpf.m](../matlab/run_phcpf.m). It can cap the footprint's aspect, convert a target
  panel area to η, and smooth the target first.
- **[matching/fit.py](../matching/fit.py)** is the exact fit test: any translation, 36 rotations,
  and non-convex panels.
- **[matching/assign.py](../matching/assign.py)** assigns one panel per scrap: as many panels as
  possible, then the least waste.
- **Not written yet:** the scrap capacity, the monotone coupling and Hall check, the feedback loop,
  the kerf, the export of cut outlines, and the viewer's fit stage.

## Commands

Run from the repository root with the project's Python environment
(`~/miniconda3/envs/scrapshell/bin/python`, see [environment.yml](../environment.yml)). Models are
viewer data ids (`metro`, or a variant such as `metro_eta_4x_smooth`). δ is a fraction of the
bounding-box diagonal and η a fraction of the surface area, as in `run_phcpf.m`.

```bash
python -m sizing.footprint                        # footprints of every model at the 15 m span, baseline δ and η
python -m sizing.footprint --eta 0.008 --models metro
python -m sizing.eta metro --eta 0.008 --smooth 400 --out results/metro_eta_4x_smooth.txt
python -m sizing.eta metro --eta 0.008 --max-aspect 2 --out results/metro_eta_4x_a2.txt
python -m matching.assign metro                   # baseline Metro against the deposit (about 5 min)
python -m matching.assign metro_eta_4x_smooth     # a variant run (about 3 min)
```

| Command | Options |
| --- | --- |
| `sizing.footprint` | `--span` (m, default 15), `--delta` (default 0.005), `--eta` (default 0.002), `--models ID ...` (default: every model in the manifest) |
| `sizing.eta MODEL` | `--eta` (default 0.002), `--max-aspect A`, `--smooth STEPS`, `--delta`, `--out FILE` (required). With `--smooth`, the target is smoothed and `--max-aspect` applies on top; without it, `--max-aspect` alone lowers η; with neither, η is constant |
| `matching.assign MODEL` | `--rotations` (default 36), `--workers` (default: CPU count − 2), `--out` (default `results/matching/<model>.json`). The deposit and the 15 m span are fixed |

A per-face η file goes to MATLAB as a variant run beside the model's baseline, for example (see
[matlab/run_eta_checks.m](../matlab/run_eta_checks.m)):

```matlab
root = startup_phcpf();
run_with_retries('metro', 'eta', fullfile(root, 'results', 'metro_eta_4x_smooth.txt'), ...
    'out', 'metro_eta_4x_smooth', 'label', 'Metro, η 4×, smoothed', 'group', 'Sizing checks');
```

## Footprints

PH-CPF sizes panels with a per-face metric, diagonal in the principal frame:

$$g = \operatorname{diag}\!\left(\frac{\tilde\kappa_1}{\delta}, \frac{\tilde\kappa_2}{\delta}\right),
\qquad \tilde\kappa_i = \sqrt{\kappa_i^2 + \epsilon^2}, \qquad \epsilon = \frac{\delta}{\eta}.$$

The field asks $U^\top g U = 1$, so the footprint on a face is the ellipse with semi-axes
$a_i = \sqrt{\delta/\tilde\kappa_i}$ along the principal directions. The cap ε bounds both semi-axes
by $\sqrt\eta$. Where a curvature is smaller than ε, the cap, not the curvature, sets the size
(column "capped").

- **Curvatures from the viewer.** The viewer data stores the ellipse axes (`stages.guide.axis1`,
  `axis2`). `load_surface` inverts them with the run's own δ and η, which may be per face:
  $\tilde\kappa_i = \delta/a_i^2$ and $|\kappa_i| = \sqrt{\max(\tilde\kappa_i^2 - \epsilon^2, 0)}$.
  Everything is converted to meters with the model at the deposit's 15 m span.
- **The panel model.** A panel is a regular hexagon in g with circumradius K = 0.70 (`PANEL_K`): in
  3D, a hexagon stretched by $a_1$ and $a_2$. Its area is $\tfrac{3\sqrt3}{2} K^2 a_1 a_2$, and the
  panel count is $\sum_f |f| / A_f$.
- **Calibration.** `calibrate` matches each baseline panel to the nearest face by centroid and fits
  K as the square root of the median of $\text{area} / (\tfrac{3\sqrt3}{2} a_1 a_2)$. K is 0.68–0.71
  on each of the six finished models, and the predicted panel counts are within 6% of the
  baseline's.

The command prints two tables:

- **Footprints:** for each model, the area, the cap, the share of the surface where the cap sets
  the size, the major semi-axis (10th, 50th and 90th percentiles), the aspect, the panel area and
  the predicted count.
- **Calibration:** the fitted K and its spread, the share of the surface the baseline's panels
  cover, and the predicted panel count against the baseline's.

## Per-face η

[sizing/eta.py](../sizing/eta.py) works per face and in closed form.

- **Aspect cap (`limit_aspect`).** The footprint's aspect is
  $\big((\kappa_b^2 + \epsilon^2)/(\kappa_s^2 + \epsilon^2)\big)^{1/4}$, where b and s are the larger
  and smaller curvatures. It falls as ε grows. The smallest ε that keeps it at most A is
  $\epsilon_A^2 = \max(\kappa_b^2 - A^4\kappa_s^2, 0)/(A^4 - 1)$, and η is lowered to that where
  needed.
- **Target area to η (`eta_for_area`).** A panel of area $A^*$ needs
  $(\kappa_1^2 + x)(\kappa_2^2 + x) = (c\,\delta/A^*)^4$, with $x = \epsilon^2$ and
  $c = \tfrac{3\sqrt3}{2}K^2$. The code takes the positive root in a form without cancellation, then
  applies the aspect cap if one is given. η never exceeds `ETA_MAX`, 16 × the baseline's
  (3.2%), the top of the ramp that rounded. Where a target is larger than the curvature allows,
  η stops there and the panel falls short of the target.
- **Smoothing (`smooth_eta`).** The target is the panel area a given η makes. Its log gets `steps`
  explicit Laplacian steps over the faces that share an edge: each step moves a face's value halfway
  (λ = 0.5) toward its neighbours' mean, with uniform weights. Then `eta_for_area` converts it back.
  `log_jump` measures the roughness that breaks rounding: the change in log footprint size across
  each edge. Its median is 0.008 at the baseline, 0.027 at 4× η, and 0.007 after 400 steps. The
  steps are counted in faces, so their reach in meters depends on the mesh: 400 steps reach 3.1 m on
  Metro and 2.3 m on Intersection and Vase ([course.md](course.md#smoothing-the-size-field-heat-diffusion-in-meters)).
- **File format.** One value per line, a fraction of the surface area, in face order. `run_phcpf.m`
  reads it through its `'eta'` option and stores the per-face η in the viewer data as a packed
  array.

## Fit test

[matching/fit.py](../matching/fit.py) decides whether a panel fits a scrap.

- **Panels** come from the final planarized frame in the viewer data. Each is flattened onto its
  best-fit plane, scaled to meters at the 15 m span, and measured from its vertex mean, or from a
  point inside it if the mean falls outside. Planarity is at most 1%, so flattening is safe.
- **The exact test.** For each rotation θ = 2πk/36, tried in order until one succeeds, the feasible
  translations are
  $F_\theta = S \setminus \bigcup_{[a,b] \subset \partial S} \bigcup_Q \operatorname{conv}\big((a - R_\theta Q) \cup (b - R_\theta Q)\big)$,
  where Q is the panel if it is convex, or each triangle of a constrained Delaunay triangulation of a
  non-convex (bow-tie) panel. The pair fits if $F_\theta$ has positive area, so a fit with exactly
  zero slack is rejected. Translation is exact; rotation is sampled.
- **Filters first.** A pair cannot fit if the scrap is smaller than the panel in area, inradius,
  circumradius or minimum width. It surely fits if the scrap's inscribed circle holds the panel's
  enclosing circle; the panel is then placed at θ = 0 on the scrap's incenter. On Metro's baseline
  this leaves 482k of the 1.74M pairs for the exact test, which takes about 5 minutes (37k pairs are
  sure fits).
- **The recorded placement** is the first rotation that fits and a point inside $F_\theta$. It is a
  valid cut position, not the one with the most clearance. Panels are not mirrored, and no kerf is
  added yet.
- Pairs are tested in parallel processes.

## Assignment

[matching/assign.py](../matching/assign.py) runs `scipy.optimize.linear_sum_assignment` on a dense
matrix, panels × the scraps that fit at least one panel. A pair that fits costs its waste, scrap area
minus panel area. A pair that does not fit costs more than any total waste.

- **The objective is lexicographic.** The solver first places as many panels as possible; an
  assertion checks this count against a maximum bipartite matching. Among those assignments, it
  then wastes the least.
- **Least waste means fewest square meters of scrap used.** When every panel is placed, the waste
  differs from the total area of the scraps used only by a constant, so the solver maximizes
  utilization. It does not prefer one pairing over another among assignments that use the same
  scraps ([course.md](course.md#match-is-a-discrete-transport-problem)).
- **Panels that fit nowhere** get scrap −1. They are counted and listed, and nothing is resized yet.
- **For comparison,** the same assignment runs on the sure pairs alone: the inscribed-circle rule.

### Output: `results/matching/<run>.json`

`summary`:

| Key | Meaning |
| --- | --- |
| `nPanels`, `nScraps`, `rotations` | Problem size |
| `pairsSure`, `pairsTested`, `pairsTestedFit` | Pairs settled by the inscribed-circle filter, sent to the exact test, and found to fit by it |
| `scrapsFittingAny`, `panelsFittingAny` | Scraps that hold some panel; panels that fit some scrap |
| `assigned`, `fitRate` | Panels placed, and their share |
| `utilization` | Placed panel area ÷ area of the scraps used |
| `panelAreaMedian` | m² |
| `usedByFamily` | Scraps used per family (Metro baseline: 192 boards, 107 shards, 96 blobs, 41 remnants) |
| `inscribedCircleRule` | `assigned` and `fitRate` with sure pairs only |
| `timeFit` | Seconds spent in the fit test |

`assignment` is a list with one entry per panel: `{panel, scrap, angle, t}`, with the rotation in
radians and the translation in meters, or `{panel, scrap: -1}` for a panel that fits nowhere. The
results so far are in [plan.md](plan.md) (Phase 2, item 6).

## Reproducing the results

`results/` is git-ignored. A fresh clone has the viewer data, including every variant run and its
per-face η, but none of the following files:

1. **Per-face η files:** the `python -m sizing.eta` commands in the header of
   [matlab/run_eta_checks.m](../matlab/run_eta_checks.m) write `results/metro_eta_4x_a2.txt`,
   `results/metro_eta_4x_smooth.txt` and `results/metro_eta_4x_smooth_a2.txt`. The ramp's file is
   written by `run_eta_checks` itself.
2. **The variant runs:** in MATLAB, `addpath matlab; run_eta_checks` (or `run_eta_checks({'name'})`
   for one). This rewrites `web/data/` and the manifest.
3. **Matching:** `python -m matching.assign <run>` for `metro`, `metro_eta_ramp`,
   `metro_eta_4x_smooth`, `metro_eta_4x_smooth_a2` and `metro_eta_4x_delta`. This takes about 12
   minutes in all.
4. **Paper figures:** `python paper/make_figures.py`, which needs `metro_eta_4x_smooth` from step 3.
5. **Course measurements:** `python scripts/course_checks.py`.

## Code and tests

| Module | What it does |
| --- | --- |
| [sizing/footprint.py](../sizing/footprint.py) | Surfaces in meters with curvatures from the viewer data; footprints for one η or one per face; the panel model and its calibration |
| [sizing/eta.py](../sizing/eta.py) | Aspect cap, target area to η, smoothing, η files |
| [matching/fit.py](../matching/fit.py) | Panels in meters; filters; the exact fit test; the fit graph over all pairs, in parallel |
| [matching/assign.py](../matching/assign.py) | Assignment, summary and placements |
| [scripts/course_checks.py](../scripts/course_checks.py) | The area-only bound and the smoothing reach in [course.md](course.md) |

The tests in [tests/](../tests/) are 25 for the footprint model, 11 for η, 20 for the sizing-check
runs and 5 for matching. Among other things, they check:

- the footprint model against the baseline's own ellipses, its invariance to scale, and K;
- that `eta_for_area` inverts the footprint, with and without the aspect cap;
- that the per-face hook reproduces the baseline;
- the outcome and continuation level of every sizing-check run;
- the fit test under translation and rotation and with non-convex shapes;
- the assignment's "most panels, then least waste" order.
