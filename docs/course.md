# Relationship to the course

How Scrap Shells relates to 6.8410 Shape Analysis (MIT, fall 2026, Justin Solomon), and in detail
to Topic 13, *Optimal Transport*
([slides](https://groups.csail.mit.edu/gdpgroup/assets/68410_fall_2026/13_optimal_transport.pdf)).
Written 2026-12-05. For each part of the lecture: whether the project already uses it, whether the
plan calls for it, and what it could still add. Ideas are ranked by cost against the deadlines in the
[project instructions](https://groups.csail.mit.edu/gdpgroup/assets/68410_fall_2026/68410_project_instructions.pdf):
the presentation on 2026-12-09 and the final paper (6–10 pages) on 2026-12-10.

The slides are cited as "OT p. N"; the PDF has one slide per page. For the project itself, see
[plan.md](plan.md) and [progress.md](progress.md).

## In short

- **Match already solves a discrete optimal transport problem.**
  [matching/assign.py](../matching/assign.py) solves the lecture's fully discrete Kantorovich
  problem (OT p. 20, 24). The only differences are unit masses, a support limited to the pairs that
  fit, and more scraps than panels. Its LP has an integral optimum, so the transport problem and
  the one-to-one assignment coincide.
- **Its cost does not depend on the pairing.** The waste of a pair, scrap area minus panel area,
  is separable. When every panel fits, every assignment that uses the same scraps costs the same.
  The solver only chooses *which* scraps to use. A second term that does depend on the pair (fit
  slack, shape match) could pick among those assignments without changing the main objective.
- **The planned size field is the lecture's 1D closed form.** The "monotone coupling" in
  [plan.md](plan.md) (Phase 1, item 2) is the quantile coupling of OT p. 18–19 and 21. It is
  optimal for any convex cost, not a heuristic, and Hall's condition reduces to comparing two
  sorted lists.
- **That 1D scalar has to be scrap capacity, not area.** Measured on the four Metro runs where
  every panel fits: with area as the only constraint, the deposit could reach 99.8–99.9%
  utilization, while the exact fit test reaches 68–77%. Nearly all waste comes from shape.
- **The size-field smoothing is a heat flow counted in faces, not meters.** The same 400 steps
  reach 3.1 m on Metro but 2.3 m on Intersection and Vase. The lecture's heat-kernel machinery
  (OT p. 45, 54) motivates setting it in meters, and "no free lunch" (OT p. 41) bears on which
  Laplacian to use.
- **The proposal's pipeline was built from this lecture's objects.** It planned power diagrams
  (semidiscrete OT, OT p. 50–52) to seed regions and centroidal Voronoi cells, a relative of the
  quantization problem on OT p. 35, to grow them. These remain the main direction for future work.
- **Not optimal transport:** PH-CPF's "power" fields (powers of complex numbers, Topic 12), the fit
  test (Minkowski sums), integer rounding and planarization.

## The lecture at a glance

| Part | Slides | Content | Use here |
| --- | --- | --- | --- |
| Construction | p. 7–22 | Couplings (p. 15), the Kantorovich problem (p. 16), $\mathcal W_p$ with a geodesic ground cost (p. 17), the 1D closed form (p. 18–19), the fully discrete LP (p. 20), semidiscrete transport and "never a reason to leapfrog mass" (p. 21), Monge (p. 22) | **High.** Match is p. 20; the size field is p. 18–19 and 21 |
| Many formulas | p. 23–26 | Earth mover's distance (p. 24), Kantorovich duality (p. 25), Benamou–Brenier (p. 26) | Medium: duality prices the feedback loop |
| Applications | p. 27–38 | Convexity and derivatives of the transport cost (p. 29), min-cost flow (p. 30), word mover's distance, registration (p. 32), caustic design (p. 33), interpolation of densities and of directional fields (p. 34), blue noise (p. 35), estimation, domain adaptation, WGAN | Medium: p. 29, 30 and 35. Caustic design is the lecture's example of OT that designs geometry |
| Discretization | p. 39–41 | Pick a formulation and a discretization; discrete Laplacians have no free lunch | Medium: size-field smoothing |
| Entropic | p. 42–46 | Entropic regularization, Sinkhorn, convolutional Wasserstein distances (heat kernel on meshes), Sinkhorn divergence | Medium: smoothing now, a soft size field later |
| Eulerian | p. 47–49 | Dynamic transport on meshes; Beckmann formulation as network flow | Low |
| Semidiscrete | p. 50–54 | Laguerre cells and power diagrams (p. 51), the concave dual with gradient ascent or Newton (p. 52), the comparison of methods (p. 54) | High for future work: the proposal's seeding step |
| Learning | p. 55–58 | Differentiating through Sinkhorn, stochastic semidiscrete OT, convex-network Monge maps | Low |
| Extensions | p. 59–66 | Barycenters (p. 60, 66), Gromov–Wasserstein (p. 62–63), gradient flows (p. 64), transport of tensor fields (p. 65) | Low: stock design, shape-aware pairing, and the metric g as a tensor field |

## Already in the project

### Match is a discrete transport problem

[matching/assign.py](../matching/assign.py) assigns n panels to m scraps. On Metro's baseline that
is 436 panels against 4000 scraps, 2579 of which could hold at least one panel. Let $T_{ij} = 1$
when panel i is cut from scrap j. In the lecture's discrete form (OT p. 20, 24):

$$\min_{T \ge 0} \sum_{ij} T_{ij}\, c_{ij} \quad\text{s.t.}\quad \sum_j T_{ij} = 1 \;\;\forall i,
\qquad \sum_i T_{ij} \le 1 \;\;\forall j.$$

Here $c_{ij} = |S_j| - |\bar P_i|$ (the waste) where panel i fits scrap j. Where it does not fit,
the cost is larger than any total waste. The problem differs from the slides in three ways:

- **Unit masses.** Every panel and every scrap has mass 1. The constraint matrix is the incidence
  matrix of a bipartite graph, which is totally unimodular, so the LP has an integral optimum. The
  "amount moved from x to y" of OT p. 15 becomes a one-to-one assignment without any rounding.
  `scipy.optimize.linear_sum_assignment` implements a Jonker–Volgenant variant (Crouse 2016, in
  [refs.bib](../paper/refs.bib) but not yet cited). It is a special-purpose solver for this LP,
  next to the simplex, interior-point and auction methods that OT p. 20 lists.
- **Partial on the scrap side.** The scrap constraint is an inequality, because the deposit holds
  4–16× each surface's area and most scraps stay unused. The slides' balanced problem would use up
  every scrap ("must cover the target", OT p. 15). A dummy panel of mass m − n, at zero cost to
  every scrap, turns it back into the balanced problem of OT p. 20 and 24: the dummy takes up the
  unused scraps.
- **Limited support.** Pairs that do not fit cost more than any total waste, so the solver uses as
  few of them as possible. When a panel cannot be placed at all, its non-fit pair is dropped
  afterwards and the panel is reported as placed nowhere (the δ and η 4× run below). The objective
  is therefore lexicographic: place as many panels as possible (checked against a maximum bipartite
  matching), then waste as little as possible.

The min-cost flow view (OT p. 30) is the same problem as a network: source → panels (supply 1) →
scraps (capacity 1) → sink. It is the natural form if one scrap may later hold several panels.
There it is only a relaxation, because two panels that each fit a scrap need not fit it together.

**The waste cost is separable.** When every panel is placed,

$$\sum_i c_{i\pi(i)} = \sum_{j \text{ used}} |S_j| - \sum_i |\bar P_i|,$$

and the second sum is fixed. The objective depends only on which scraps are used, not on which
panel goes to which scrap; the fit constraint alone shapes the pairing. In the lecture's terms, any
cost of the form $c_{ij} = f_j - g_i$ gives every coupling with the same marginals the same cost.
Two consequences:

1. The current objective is right for **Least waste**: it uses the smallest total scrap area that
   still places every panel, which means the highest utilization.
2. Many assignments use the same scraps, and the solver picks among them arbitrarily. A term that
   depends on the pair could make that choice without changing the main objective, as long as it
   is applied lexicographically or kept smaller than the smallest difference in used scrap area.
   Candidates:
   - **Fit slack:** how much the panel could grow and still fit. This is the margin for kerf and
     fabrication error, and the planned viewer stage 9 colours panels by it.
   - **Shape match:** panel aspect against scrap aspect. plan.md found that 3.5–5:1 boards use 53%
     of their area with a 5:1 panel but only 16% with a round one.

   Choosing this ground cost is the modelling decision of OT p. 16–17 and 24.

**Mean waste is a transport distance.** A scrap that holds a panel is at least as large as it, so
the mean waste per panel equals the 1D Wasserstein-1 distance (OT p. 18–19) between the panel areas
and the areas of the scraps the solver chose. No coupling of the two lists can cost less than the
difference of their means, and the assignment costs exactly that. So utilization is
$\bar p / (\bar p + \mathcal W_1)$, with $\bar p$ the mean panel area. This restates the
utilization rather than adding information, because the distance is taken against the scraps the
solver chose. It is a one-line way to say in the paper that waste is a transport cost.

### Where the waste comes from: shape, not size

A check that ignores shape: give each panel, largest first, the smallest unused scrap with at least
its area. Each panel's feasible scraps are nested, so this choice is optimal when area is the only
constraint: it is the 1D monotone transport of OT p. 21 with a one-sided cost. Against the exact
fit test and assignment on the five Metro runs:

| Run | Panels | Fit rate, area only | Fit rate, exact | Utilization, area only | Utilization, exact |
| --- | ---: | ---: | ---: | ---: | ---: |
| Baseline (η 0.2%) | 436 | 100% | 100% | 99.9% | 77% |
| η 1× to 16× | 233 | 100% | 100% | 99.8% | 70% |
| η 4×, smoothed, aspect ≤ 2 | 261 | 100% | 100% | 99.9% | 72% |
| η 4×, smoothed | 224 | 100% | 100% | 99.9% | 68% |
| δ and η 4× | 89 | 78% | 20% | 98.0% | 71% |

With area as the only test, the deposit nearly always has a scrap just larger than each panel, so
the real 23–32% waste comes from shape. In the δ and η 4× run, 22 of the 80 missing percentage
points of fit are size (no scrap is large enough even by area) and 58 are shape. A transport
step on a single number has to use a number that knows shape: the planned scrap capacity (the
largest panel of a given aspect that the scrap holds; plan.md Phase 1, item 2), not area.
Reproduce with `python scripts/course_checks.py` (see [Reproducing](#reproducing-the-numbers)).

### The proposal's pipeline came from this lecture

The proposal (2026-10-13) planned four main steps, plus Check and Cut:

- **Seed** with power diagrams and optimal transport. Power diagrams are the Laguerre cells of
  semidiscrete OT (OT p. 51). Aurenhammer, Hoffmann and Aronov 1998, which the paper cites for
  them, is the theorem behind this: a power diagram with prescribed cell areas solves the
  least-squares assignment.
- **Match** by an optimal-transport assignment (OT p. 20, 24).
- **Grow** centroidal Voronoi cells on geodesics. A CVT is the quantization problem of OT p. 35
  with the Dirac masses left free, so the cells are Voronoi cells. With the equal masses 1/n that
  p. 35 prints, the cells become a power diagram of equal-area cells instead (de Goes et al. 2012).
- **Intersect** tangent planes to close the shell.

[plan.md](plan.md#why-this-instead-of-the-proposals-pipeline) explains why the project moved to
PH-CPF. Optimal transport kept two roles: the size field (1D) and Match (discrete). Table 1 in the
paper records the mapping.

## Planned, and the lecture covers it

### The size field's monotone coupling is the 1D closed form

plan.md (Phase 1, item 2) does three things:

- It sorts faces by their *room*: the largest panel their curvature allows at an aspect of at most 2.
- It sorts scraps by their *capacity*. Both lists run largest first.
- It walks the two lists together.

This is the 1D optimal transport of OT p. 18–19. In one dimension the optimal plan is monotone: the
support of the plan on OT p. 18 is a monotone curve, and OT p. 21 says there is "never a reason to
leapfrog mass". The plan is given by quantile functions:

$$T = F_\nu^{-1} \circ F_\mu, \qquad \mathcal W_1(\mu,\nu) = \int |F_\mu(s) - F_\nu(s)|\,ds, \qquad
\mathcal W_2^2(\mu,\nu) = \int_0^1 \big(F_\mu^{-1}(\ell) - F_\nu^{-1}(\ell)\big)^2 d\ell,$$

with F the cumulative distribution over sizes s and ℓ the quantile.

The walk is therefore optimal for any convex cost of the size mismatch. It takes a few lines of
code (cumulative sums and `np.searchsorted`):

- **μ, the surface:** room values weighted by face area,
  $\mu = \frac{1}{|M|}\sum_f |f|\,\delta_{r_f}$, with |M| the surface area. Flat faces have
  unbounded room (plan.md), so cap it first, for example at the largest capacity in the stock.
- **ν, the stock:** with $q_j$ the capacity of scrap j, weighted by the area that scrap covers,
  $\nu = \frac{1}{|M|}\sum_j q_j\,\delta_{q_j}$ over the largest scraps until their capacities add
  up to |M| (the last one in part). Taking the largest first is a modelling choice for
  **Fewest pieces**, not a result from the lecture: the slides treat balanced transport, which never
  has to decide which part of an oversupplied stock to use.
- **Target:** $A^*_f = \min(T(r_f), r_f)$, smoothed and then converted to η by
  `eta_for_area` in [sizing/eta.py](../sizing/eta.py). Each face is one atom of μ, so its mass can
  straddle two scraps; pick a convention, such as the scrap at the face's middle quantile.

**Hall's condition is a comparison of two sorted lists.** The paper (§3) states it as follows: for
every size a, at least as many scraps hold a panel of size a as the layout has panels of size at
least a. Sort the panel sizes $p_{(1)} \ge p_{(2)} \ge \dots$ and the capacities
$q_{(1)} \ge q_{(2)} \ge \dots$. The condition holds exactly when $q_{(k)} \ge p_{(k)}$ for every k,
and then the sorted pairing is a valid assignment: the monotone coupling again. In terms of
distributions, the stock's counts must dominate the layout's counts at every threshold (compare the
CDF picture of OT p. 19).

The targets satisfy the condition by construction only where $A^*_f = T(r_f)$: there, the area a
scrap claims holds exactly one panel of that scrap's size. Where the room clips the target
($A^*_f = r_f < T(r_f)$), the same area holds more than one smaller panel, and the extra panels need
scraps the coupling left out. For example, a surface of area 10 with room 4 everywhere, against two
scraps of capacity 5, asks for 2.5 panels of size 4. So check the condition on the targets, and
again on the panels PH-CPF actually produces, which only approximate the targets. Both checks are
cheap.

**What 1D leaves out.** OT p. 19 warns that the closed form "doesn't extend past 1d!". The coupling
ignores where faces sit on the surface, so smoothing has to restore spatial coherence (next
section). It also fixes the aspect at 2 instead of choosing it. Making aspect a second variable
turns the problem into transport between (size, aspect) histograms. That has no closed form, but it
is a small LP (OT p. 20) or Sinkhorn problem (OT p. 43–44), for example 30 size bins × 5 aspect
bins.

### Smoothing the size field: heat diffusion in meters

`smooth_log` in [sizing/eta.py](../sizing/eta.py) takes explicit steps of the combinatorial
(uniform-weight) Laplacian over the face adjacency: each step moves a face's log size halfway to
its neighbours' mean. This is a discrete heat flow. Convolutional Wasserstein distances use the same
kind of operator as the Sinkhorn kernel on meshes (OT p. 45; "works on mesh using heat kernel",
OT p. 54). The lecture points to two problems with the current step.

**The reach depends on the mesh, not on meters.** Diffusing an impulse from 40 faces per model and
taking the median RMS distance it spreads, at the deposit's 15 m span:

| Model | Faces | Centroid spacing | 100 steps | 400 steps |
| --- | ---: | ---: | ---: | ---: |
| Metro | 1418 | 0.27 m | 1.75 m | 3.12 m |
| Intersection | 1423 | 0.20 m | 1.28 m | 2.25 m |
| Vase | 2404 | 0.18 m | 1.26 m | 2.27 m |
| Sphere with cones | 1972 | 0.23 m | 1.55 m | 2.69 m |

On Metro, 400 steps smooth over about 8 baseline panel radii (median enclosing radius 0.39 m). On
Intersection and Vase the same count smooths over about 28% less distance, and on Sphere with cones
14% less. For the Phase 3 experiments, the smoothing should be set in meters. Two ways to do that:

- Scale the step count inversely with the squared face spacing. The reach grows like $h\sqrt k$ for
  spacing h and k steps, so reaching a length L takes $k \propto (L/h)^2$ steps: about 730 on
  Intersection to match Metro's 3.1 m.
- Better: take one implicit heat step, $(A + tL)\,x = A \log A^*$, with a face-area mass matrix A,
  an edge-weighted Laplacian L and t in m². This is a single sparse solve.

**No free lunch (OT p. 41).** No discrete Laplacian has every property of the smooth one.

- **Uniform weights** (the current one) lack linear precision, so the result depends on the
  triangulation. On these fairly regular meshes that matters little.
- **Cotan weights** converge under refinement, but they can be negative (cotan fails POS in the
  p. 41 table). Negative weights break the maximum principle that smoothing log sizes relies on.
- **Finite-volume weights** on the faces, $|e|/d$ for an edge of length |e| between centroids d
  apart, stay positive and are less sensitive to the triangulation. This Laplacian is not in the
  p. 41 table.

Keep the current 400-step run as the reference, since it is what made 4× η round. Before replacing
it, check that the new smoothing keeps the median log-size jump across an edge at or below 0.008.

### The feedback loop as dual ascent

plan.md (Phase 2, item 7) plans to lower η around panels that fit no scrap and then rerun. The
lecture gives this loop a precise template.

**Kantorovich duality (OT p. 25)** attaches a potential to every panel and every scrap, and OT p. 29
notes that transport costs can be differentiated with respect to their inputs; the potentials are
those derivatives. In the assignment LP above, the potentials mean two things:

- **A panel's potential** $u_i$ is its marginal cost. With the waste cost, $u_i + |\bar P_i|$ is
  the scrap area the panel effectively pays for, given the competition for scraps. Panels with a
  high price are where the surface asks for sizes or shapes that the stock serves badly, so they are
  the first to shrink or reshape. Ranking by $u_i$ alone ranks by marginal waste, which favours
  small panels, so say which ranking is used. A panel placed nowhere gets the prohibitive cost.
- **A scrap's potential** $v_j \le 0$: $-v_j$ is how much one more copy of that scrap would save,
  at most.

**The semidiscrete algorithm (OT p. 52)** is gradient ascent on a concave dual whose gradient is the
target mass minus the mass received. The feedback loop has the same shape: for each size class,
compare the panels the mesh produced with the scraps that can hold them, and move the size target in
the direction of the mismatch.

`linear_sum_assignment` does not return potentials. HiGHS does
(`scipy.optimize.linprog(method="highs")`). Solve the same LP with one variable per fitting pair
(about 301k on Metro's baseline: 37k sure fits plus 264k tested fits), plus a costly slack per panel
for "placed nowhere". The potentials come back in `res.eqlin.marginals` and
`res.ineqlin.marginals`. Use `method="highs-ds"` (dual simplex), which returns a vertex of the LP
and therefore an integral solution. A degenerate LP's potentials are not unique, so use them to
rank panels, not as exact values.

Before the final paper this is optional. Every panel fits up to a 0.5 m² median panel (the η-only
runs); only at about 1 m² (δ and η 4×) do just 20% fit. The loop would fire only once panels grow
past that. It is still a good way to describe the loop in the paper.

## Further ideas from the lecture

These are ranked by how much they could add. None is needed for the final paper; all suit its
future-work section.

1. **Semidiscrete seeding, one cell per scrap (OT p. 21, 35, 50–54).** This is the proposal's
   seeding step.
   - **Setup:** treat the surface as a density and the chosen scraps as Diracs whose masses are
     their capacities. Choose the scraps so that their capacities add up to the surface area: the
     problem is then balanced.
   - **Result:** the Laguerre cells (p. 51) split the surface into one region per scrap, each with
     that scrap's capacity as its area. Moving each site to its cell's centroid makes the cells
     round. That is the capacity-constrained iteration of de Goes et al. 2012, which p. 52 cites;
     p. 35 shows its result, not the iteration. The cell areas give a piecewise-constant target
     size that, unlike the 1D coupling's, is spatially coherent, and it can feed `eta_for_area` as
     it is.
   - **Convergence:** the dual is concave (p. 52), so gradient ascent with suitable steps converges.
     The global convergence of Newton's method that p. 52 cites is proven for Euclidean-type costs,
     not for a geodesic cost on a surface.
   - **Costs:**
     - a geodesic or heat-kernel ground cost on the surface instead of Euclidean distance (p. 17);
     - a sample of the surface finer than Metro's mesh, which has about 3 faces per panel;
     - "expensive computational geometry algorithms" (p. 54). On a sampled surface, the fully
       discrete LP or Sinkhorn avoids building power diagrams.
2. **Entropic size field (OT p. 43–45, 54).** The entropic plan between the surface and the scraps'
   sites is "blurry" (p. 54), and here that is wanted. Averaging the scrap sizes each face receives
   gives a smooth size field directly, with α setting the smoothing length. With the mesh heat
   kernel as K (p. 45), transport and smoothing become one step.
3. **Stock design by barycenters (OT p. 60, 66).** One deposit serves every model. The
   $\mathcal W_2$ barycenter of several surfaces' panel-size distributions is the size distribution
   closest to all of them, in the sense of the summed $\mathcal W_2^2$. In 1D it is the average of
   their quantile functions (p. 19), a one-line computation. Being closest is not the same as
   serving them all:
   - to pass Hall's condition on every model, the stock's counts must dominate each model's
     counts, which takes the pointwise maximum of their survival functions;
   - to build all the models at once, the stock must hold the sum of their counts.

   Displacement interpolation between two size distributions (p. 26, 34) gives the planned deposit
   ablation (plan.md Phase 3, "a deposit with a different size spread") a principled one-parameter
   family.
4. **Shape-aware pairing by Gromov–Wasserstein (OT p. 62–63).** GW compares shapes without a common
   frame, so it ignores the rotation and translation a panel is cut at. It could score how similar a
   panel and a scrap are, as the secondary pair cost above. It measures similarity, not containment,
   so it can never replace the fit test.
5. **The sizing metric is a tensor field (OT p. 65).** PH-CPF's g is a field of 2×2 symmetric
   positive-definite matrices, the kind of object that tensor-valued ("quantum") OT transports. The
   slide lists curved surfaces as an open problem, so this is a connection to mention, not a tool
   to use.
6. **OT as a geometry measure (OT p. 32, 46).** A Sinkhorn divergence between the panel mesh and the
   target surface would add an area-aware fidelity next to the maximum distance ÷ bbd. Low value:
   the Geometry objective is already met.
7. **Caustic design (OT p. 33)** is the lecture's example of transport that produces geometry. It is
   worth one sentence in related work.

## Not optimal transport

- **PH-CPF's "power" field.** The coordinate power field compares lattices through n-th powers of
  complex numbers, which removes the 60° ambiguity
  ([baseline.md, stage 4](baseline.md#4-coordinate-power-field)). That is the vector-field
  representation of Topic 12 and has nothing to do with power diagrams (OT p. 51).
- **The fit test** ([matching/fit.py](../matching/fit.py)) tests containment with Minkowski sums,
  which belongs to the nesting literature; the lecture does not cover containment.
- **Integer rounding, isoline meshing and planarization** are parameterization and optimization.
- **Shards** are random Voronoi cells ([stock/shapes.py](../stock/shapes.py)). A Voronoi diagram is
  the equal-weight case of a power diagram (OT p. 51), but no transport is involved.

## Other course topics in the project

This table maps the project to the topic titles on the
[course page](https://groups.csail.mit.edu/gdpgroup/68410_fall_2026.html). Only the optimal
transport slides were read for this document.

| Topic | In the project |
| --- | --- |
| 2. Linear and variational problems | The Levenberg–Marquardt field solve, the seamless Poisson system and the planarizer; the closed-form quadratic for each face's η |
| 3. Curves | Scrap outlines as planar polygons; shape descriptors in [stock/describe.py](../stock/describe.py) (inscribed circle, minimum-area rectangle, …) |
| 4. Surfaces, 5. Curvature | Per-face shape operator, principal curvatures and curvature regions (stages 2–3); footprint semi-axes $\sqrt{\delta/\tilde\kappa_i}$; [sizing/footprint.py](../sizing/footprint.py) recovers the curvatures from the sizing ellipses |
| 6. Distances | The proposal's growing step (geodesics); the ground cost for transport on a surface (OT p. 17). Not used now |
| 7. Inverse distance problems (course notes chapter 7: embedding and parameterization) | Seamless parameterization and integer rounding (stage 5) |
| 8–10. Laplacians | The Poisson system (stage 5); size-field smoothing in [sizing/eta.py](../sizing/eta.py) and the heat-step alternative above |
| 11. Manifold optimization | Unit normals in the planarizer, where only the normal's direction enters the planarity term ([README](../README.md#differences-from-the-official-implementation)) |
| 12. Vector fields | The guiding 2-RoSy field, the coordinate power field, matching and singularities, cut and comb (stages 3–5) |
| 13. Optimal transport | This document |
| 14. Surface correspondence | Not used; Gromov–Wasserstein (idea 4) is the bridge |

## What to do before the deadlines

| Step | Lecture | Effort | Feeds |
| --- | --- | --- | --- |
| 1. In the paper, call Match a discrete OT problem with an integral optimum, a limited support and a separable cost; cite Crouse 2016 for the solver | p. 20, 24, 30 | 30 min | Technical approach |
| 2. Scrap capacity and the monotone coupling by quantiles; check Hall's condition after each run | p. 18–19, 21 | The planned item | Method B |
| 3. Report the area-only bound ("the waste is shape"); optionally, utilization as $\bar p/(\bar p + \mathcal W_1)$ | p. 18–19, 21 | Measured here; 15 min to write | Results |
| 4. Smoothing in meters before running the other models | p. 41, 45, 54 | 1–2 h | Phase 3 on Intersection, Vase, Sphere with cones |
| 5. Potentials for the feedback loop | p. 25, 29, 52 | Half a day | Method C, if time allows |
| 6. Semidiscrete seeding, entropic size field, barycenter stock, GW pairing | p. 33–35, 43–45, 50–66 | Days | Future work |

**Citing.** For any of these, cite the papers rather than the slides, and check them first. The
lecture's references that matter here are:

- Cuturi 2013, Sinkhorn distances;
- Solomon et al. 2015, convolutional Wasserstein distances;
- de Goes et al. 2012, blue noise through optimal transport;
- Kitagawa, Mérigot and Thibert, Newton's method for semidiscrete OT;
- Agueh and Carlier, barycenters;
- Mémoli, Gromov–Wasserstein;
- Peyré et al., quantum OT for tensor fields.

Some slide labels differ from the published papers, so check before citing. These
identifications are likely, not certain:

- "[Genevay et al. 2016]" on OT p. 46 and 56 is probably Genevay, Peyré and Cuturi, AISTATS 2018.
- "[Vaxman & Solomon 2019]" on OT p. 34 is probably Solomon and Vaxman, SIGGRAPH 2019 (the author
  order differs).
- Several slide years are preprint years: Agueh and Carlier 2010 (SIAM J. Math. Anal. 2011),
  Kitagawa, Mérigot and Thibert 2016 (JEMS 2019), and Peyré et al. 2017 (Eur. J. Appl. Math. 2019).

[refs.bib](../paper/refs.bib) already has Peyré and Cuturi's book, Kuhn 1955, Crouse 2016, Du, Faber
and Gunzburger 1999 (CVT), and two papers on power diagrams: Aurenhammer 1987, and Aurenhammer,
Hoffmann and Aronov 1998, the semidiscrete transport theorem.

## Reproducing the numbers

`python scripts/course_checks.py` (repo root, scrapshell env) prints both tables above. The
area-only table needs `results/matching/<run>.json`, which `python -m matching.assign <run>`
writes. `results/` is git-ignored, and the fit test takes about 5 minutes for Metro's baseline.
