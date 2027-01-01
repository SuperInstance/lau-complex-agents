# Changelog

## 0.2.0

Fixes. Several signatures now return `Option` or `Result` where no answer is possible.

- Polygon integrals were always 0; the potential gradient pointed the wrong way; Laurent coefficients were shifted by one; residues of simple poles were biased; the harmonic conjugate integrated the wrong derivative.
- Non-monic polynomials gave wrong roots. Three-point Mobius maps, the Mandelbrot distance estimate, the Robin constant and the cut on the negative axis were wrong.
- Checks with no samples passed; NaN counted as inside the Mandelbrot set.
- Singularity classification says `Unknown` when the samples do not settle it.
- `AgentState::on_decision_boundary` is now `inside_set`; `BoundaryClassification::in_set` and `ReasoningReport::potential` are `Option`.
- Removed `approximate_riemann_mapping` and `approximate_fekete_points` (neither computed what it named; the latter moved points the wrong way) and the unused `FatouComponent`.

