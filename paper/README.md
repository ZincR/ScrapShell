# Paper: Scrap Shells

The course write-up, in the 6.8410 LaTeX template (from `../paper_template.zip`).

```bash
cd paper && latexmk -pdf scrapshells.tex     # -> scrapshells.pdf
latexmk -c                                    # remove build files
```

Every `\todo{...}` (red) and `\pending{...}` (blue) note prints in the PDF. Set `\draftfalse` near the
top of `scrapshells.tex` to hide them all for a clean build.

| File | Content |
| --- | --- |
| `scrapshells.tex` | The paper |
| `refs.bib` | Bibliography, checked against online sources |
| `make_figures.py`, `figures/` | `python paper/make_figures.py` (repo root, scrapshell env) writes `hero.pdf` (Metro, smoothed 4× run, from scrap to shell), `stock.pdf` and `sizes.pdf` in plain matplotlib style. It reads `results/matching/metro_eta_4x_smooth.json`, which is git-ignored: run `python -m matching.assign metro_eta_4x_smooth` first (about 3 minutes). The baseline figure uses the viewer screenshots `ck_metro_s{2,4,7,8}.png`; the other PNGs are from the earlier draft and unused |
| `make_pipeline.py` | Writes `figures/pipeline.pdf` and `.png` (same input as above); not included in the paper yet |
| `68410publ.cls`, `68410.sty`, `eg-alpha-doi.bst`, … | The course template, unchanged |

## Deadlines

From the course's project instructions.

| Milestone | Due | Requirement |
| --- | --- | --- |
| First draft | 2026-11-24, 8 pm (done) | ≥ 5 pages; near-complete introduction and related work; reasonable progress on the rest |
| Presentation | 2026-12-09, in class | 5–7 minute talk with a few slides, then 5 minutes of Q&A |
| Final paper | 2026-12-10, 8 pm | 6–10 pages including figures and citations: introduction, related work, technical approach, results, contributions (with an exact account of AI-tool use). No code in the write-up; pseudocode is fine. Late days cannot be used |

## Outline and status

About 6 pages (first draft). Not-yet-implemented parts are one-line PENDING notes.

| § | Section | Status | Content |
| --- | --- | --- | --- |
| | Teaser, abstract | Done | Hero: one Metro run from scrap to shell; abstract opens with the checkpoint's framing sentence |
| 1 | Introduction | Near-complete | Proposal's wording for the question, the three objectives and the working hypothesis; the fit finding; contributions |
| 2 | Related work | Near-complete | Surface-driven / stock-driven split from the proposal deck, with Baas 2025, Favilli 2025, Aljabri 2026; nesting and assignment |
| 3 | Problem statement | Done | Fit / Geometry / No gaps, tolerance ε as in the proposal (ε = δ/2); Hall-type condition |
| 4 | Technical approach | Done | Table 1 maps the proposal's Seed / Match / Grow / Intersect / Check / Cut onto the current pipeline |
| 4.1–4.2 | Baseline, implementation | Done | The checkpoint's five steps and implementation text, with equations; repo link |
| 4.3 | Footprints and a per-face cap | Done | Target area → η_f (Eq. epsroot, corrected 2026-12-05 to 4C_f⁴), smoothing |
| 4.4 | Stock, fit test and assignment | Done | Capacities / OT size field / feedback PENDING |
| 5.1 | Baseline reproduction | Done | The checkpoint's Figure 1 and experiment text, Table 2 |
| 5.2–5.3 | Footprint model and per-face cap; fit against the stock | Done | Table 3, Figure 4 |
| 6 | Next steps | Short | |
| 7 | Contributions + AI use | Confirm | AI statement merges the proposal's and checkpoint's |

## For the final paper

1. Scrap capacity (`sizing/capacity.py`, not written yet) and the monotone coupling, which is the
   1D optimal transport of the course lecture ([docs/course.md](../docs/course.md)); first plot of
   η_f on Metro (§4.3–4.4).
2. Methods A / B / C on Metro, Intersection, Vase and Sphere with cones, compared by pieces used at a
   100% fit rate and by utilization (plain PH-CPF already fits every Metro panel at its own size);
   a table, and a figure of panels inside their scraps.
3. The feedback loop (shrink η_f where panels fit nowhere), if time allows: at the sizes tested so
   far every panel fits, so it rarely fires.
4. The course connection ([docs/course.md](../docs/course.md), "What to do before the deadlines"):
   describe Match as a discrete optimal transport problem with an integral optimum and a separable
   waste cost, cite Crouse 2016 (already in `refs.bib`) for `linear_sum_assignment`, and report that
   on the four Metro runs where every panel fits, the deposit would reach 99.8–99.9% utilization by
   area alone against 68–77% with the exact fit test: the waste is shape.
5. "No gaps" (§3, "covers M"): on the open shells the dual leaves a boundary band uncovered (panels
   cover 75–85% of the surface); say "no gaps inside the shell" or report the coverage.
6. Investigate the extra singularities at a larger cap and the mesher crash (§5.2).
7. Contributions (§7): describe exactly how AI tools were used (course policy). Single author: Ning
   Zhang.
8. Trim §4.1's reproduction details if space is short; a Vase / Intersection results figure is
   ready (`figures/vase_s8.png`, `figures/intersection_s8.png`).
