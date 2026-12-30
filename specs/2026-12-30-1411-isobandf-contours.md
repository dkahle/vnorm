# vnorm — Tracing Varieties with isobandf in geom_variety()

**Purpose:** Record of David's request: "in a separate branch I would like to
re-base geom_variety() on isobandf". Covers the design, what changes for users,
the validation, and what is left to do.

**Repository:** `dkahle/vnorm`, branch `isobandf` (local; not pushed), off
`main` at `0b4a210`, so that it and `stanli` can merge in either order. A trial
merge of the two has no conflicts.
**Commits:** `8667735` (tracing), `ef59975` (high-degree polynomials).
**Toolchain:** R 4.6.1 (arm64 macOS), isobandf from GitHub at `13c64af`
(2026-12-28). The `geom_variety()` tests also pass with the copy David
installed on 2026-12-19. Both are version 0.0.0.9000.

---

## 1. Design

`geom_variety()` evaluated the polynomial on a 201 x 201 grid and contoured the
values with `grDevices::contourLines()`. It now gives the polynomial itself to
`isobandf::isolines_f()`.

- **Search.** isobandf searches 16 x 16 cells by default, which missed an oval
  of radius 0.03 that the grid found. Polynomials are cheap, so the search mesh
  has the first power of two at least as fine as `nx` and `ny`: 256 x 256 cells
  by default.
- **Following.** Curves are followed on a mesh four times finer than the
  search. Shifted contours are followed on the search mesh, since comparing
  them with one another afterward takes time and memory quadratic in their
  length. Fragmented contours are traced again, up to four times finer, as
  before.
- **Refinement.** Each crossed edge is bisected 20 times, which puts vertices on
  the curve to rounding error. Ordinary curves no longer need projecting.
- **Ties.** isobandf treats values at the level as above it, so the
  perturbation of grid values equal to zero is gone.

The code for one polynomial and for a list was duplicated; both now call
`variety_paths()`. The projection evaluates gradients for all points at once.

**Dependencies.** isobandf joins Imports, and `Remotes` says where to find it,
so `install_github("dkahle/vnorm")` and CI should install it. vctrs, which only
the old code used, is gone.

## 2. What changes for users

- `method` picks one of isobandf's seven tracing methods. The default is
  `"quadtree"`.
- `n`, `nx`, and `ny` set the search. Only `"grid"` and `"triangles"` use that
  grid itself; the others use a square mesh.
- Paths of ordinary curves have about five times as many vertices.
- High-degree polynomials draw. Values within 1.5e-6 of zero, relative to the
  largest on the grid, counted as zero in the check for a sign change. The
  degree-14 polynomial `lissajous(5, 7, 0, 0)` runs from -1 to 1.2e8 on the
  default window, so its plot was empty. The tolerance is now a bound on the
  rounding error at each point.
- "near-zero values remain on the plotting grid" no longer appears when the
  shifted polynomial does change sign.

## 3. Validation

**Distance to the curve.** The farthest that any of 1500 points on the true
curve is from the drawn one. References come from isobandf at 8192 cells per
axis, on the unsquared polynomial for squares:

| Curve | Before | Now |
|---|---|---|
| Circle | 1.1e-4 | 4.6e-6 |
| Heart | 9.7e-4 | 8.2e-5 |
| Folium | 9.0e-3 | 6.4e-4 |
| Cusp between grid rows | 4.7e-2 | 5.5e-3 |
| Crossing between grid points | 6.0e-3 | 5.4e-4 |
| Lissajous (3, 4) | 1.3e-2 | 1.9e-3 |
| Lissajous (5, 7) | nothing drawn | 3.2e-3 |
| Squared heart | 1.7 (55% of the curve missing) | 9.8e-3 |
| Squared Lissajous (3, 4) | 1.4 (69% missing) | 8.2e-3 |
| Squared crossing, shift -0.004 | 9.7e-3 | 1.0e-2 |

Of the 25 curves tried, none is drawn less completely than before, and only the
squared crossing is farther from its reference, by 6%, in the corners of the
window.

**Time.** Building a plot takes about as long as before for ordinary curves
(0.04 to 0.14 s). Squares vary: the squared folium went from 4.7 to 1.6 s, the
squared circle from 0.24 to 0.38 s, and the squared heart from 0.6 to 1.4 s,
now that it is traced whole.

**Sign changes.** Of 360 squares of products of lines, evaluated at points on
the lines, 150 had values of the wrong sign from rounding. None was taken for a
sign change; the largest was 0.08% of the tolerance.

**Tests.** Merged with `stanli`: 860 expectations, 0 failures, 1 skip, and
`R CMD check --as-cran --no-tests --no-manual` gives Status: OK. On this branch
alone, with the Stan models compiled, the check also gives Status: OK, and the
three `geom_variety()` test files pass. The Stan tests were not run again on
CmdStan, since nothing they use has changed.

Five of the six new tests of the tracing fail on the old code, or with
isobandf's default search.

One threshold was loosened. Repeated crossings closed to within 1e-6 of the
singular point; the projection now stops 1.6e-6 away, where the quartic is
already zero to 1e-23, and the test allows 1e-5.

## 4. Open items

- **CRAN.** isobandf is not on CRAN and vnorm now requires it, so isobandf has
  to go first. `Remotes` must be dropped for the submission.
- **isobandf's version** has been 0.0.0.9000 throughout, so DESCRIPTION cannot
  ask for the fixes of 2026-12-22. Raise it there, then require it here.
- **README figures, `docs/`** still show the old contours. Re-knit and rebuild on
  merging, with those of `stanli`.
- **The squared heart** strays about 0.02 from the curve near (1, 0) and (-1, 0),
  which are singular points. The projection does this, as it did before.
- `should_prune_projected_fragments()` and `prune_nearby_short_fragments()` are
  not used, and were not before.
