# vnorm — Sampling with stanli Instead of CmdStan

**Purpose:** Record of the trial David asked for: "make a branch ... where we
test out rebasing this project on stanli". Covers the design, what changed for
users, the validation, and what is left to do.

**Decided 2026-12-30:** vnorm stays on stanli. The branch is not merged until it
has proved stable. CRAN users must be able to use vnorm, so stanli is optional
(section 1.1). The compiled-model functions and arguments are removed.

**Repository:** `dkahle/vnorm`, branch `stanli` (local; not pushed), off
`main` at `0b4a210`.
**Commits:** `0c70f72` (backend), `dcd8baf` (README, CI), `1701674` (compiled
models removed), `5f00820` (stanli optional, `install_stanli()`), `ec52308` (README).
**Toolchain:** R 4.6.1 (arm64 macOS), stanli 0.47.0 (r-universe), mpoly
1.1.2.900. Compared with CmdStan 2.38.0 (cmdstanr 0.9.0), through the vnorm
installed on 2026-10-31.

---

## 1. Design

stanli interprets Stan programs and compiles them to native code while they
run, with no C++ toolchain. It builds a model from one of `rvnorm()`'s
programs in about 5 ms, after about 1.5 s to load on the first use in a
session. The 36 templates existed to avoid CmdStan's compile, so they have no
purpose here.

`rvnorm()` now always samples the program `create_stan_code()` writes, through
`stanli::cstan_model(code)$sample()`. That adapter takes cmdstanr's argument
names, so `...` keeps its meaning, and "stanfit" output keeps `$draws()`,
`$summary()`, and so on.

Gone: `src/`, `cleanup`, `cleanup.win`, `inst/setup.R`, the compile cache, the
template generators, the coefficient-data and x/y/z-remapping helpers, and the
imports of cmdstanr, instantiate, and digest. New: stanli, and posterior, which
`$draws()` needs.

The templates did two more things, which the generated programs now do:

- **Partials.** Templates returned `dgx`, `dgy`, ... and took `ndg` from them.
  Generated programs expanded |grad g|^2 into one polynomial, whose terms
  cancel near singular points. They now write `dg<var>` and
  `ndg = sqrt(dgx^2+dgy^2)`.
- **Any variable name.** Remapping to x/y/z hid clashes with the program's own
  names (`g`, `si`, `J`) and with Stan's reserved words (`data`, `lower`,
  `int`). `stan_var_names()` appends `_v` to such names, and
  `restore_var_names()` undoes that in the output. `stan_reserved_words` lists
  the 52 words stanli 0.47.0's parser refuses, so that `code_only = TRUE` works
  without stanli; a test compares the list with the parser.

### 1.1 stanli is optional

CRAN packages can only require packages that are on CRAN, and stanli is not. It
is in Suggests, and `Additional_repositories` names its R-universe repository.

- `install_stanli()` installs it from there, and its dependencies from the
  user's repositories (cloud.r-project.org if no mirror is set). It does nothing
  if a recent enough version is installed, unless `force = TRUE`, and stops if
  the installation fails, where `install.packages()` only warns.
- `stan_model()` is the only place that calls stanli. If stanli is missing or
  too old, it stops with a message that names `install_stanli()`. vnorm never
  installs anything by itself, which CRAN does not allow.
- Everything else works without stanli: `rejection = TRUE`,
  `code_only = TRUE`, `pdvnorm()`, projection, and plotting.
- R-universe has stanli binaries for recent R on macOS and Windows. On Linux it
  is compiled from source, which needs a C++20 compiler.

## 2. What changes for users

| | CmdStan | stanli |
|---|---|---|
| `pre_compiled`, `user_compiled` | Choose a compiled model | Removed |
| `compile_stan_code()`, `remove_stan_files()` | Manage compiled models | Removed |
| Installation | cmdstanr, CmdStan, and a C++ toolchain | `install_stanli()` |
| `output = "stanfit"` | `CmdStanMCMC` | `stanli_cstanfit`. `$draws(format = "df")` is an error; use `"draws_df"`. No CSV files |
| Names in "stanfit" output | x, y, z for template models | The polynomial's own, apart from `_v` names |
| `"tibble"` partials | `dgx`, `dgy`, `dgz` for templates, whatever the variables; none otherwise | `dg<var>` for every single polynomial |
| `...` | CmdStan arguments | stanli's; `sig_figs`, `output_dir`, `output_basename` are errors |
| `seed` | Up to 2^32 - 1 | Up to 2^31 - 1 |
| Draws for a given seed | Fixed by CmdStan | May change with any stanli release |
| Precision of draws and data | 8 digits (CSV), 17 (vnorm's JSON) | Exact doubles |

`refresh = -1`, which the examples use, is an error in stanli, so `rvnorm()`
passes 0 for negative values.

## 3. Validation

**Tests.** Every file passes in both setups below. The one skip with stanli is
`skip_on_cran()` under a direct run; the rest are tests that sample with Stan.

| Setup | Expectations | Failures | Skips | `R CMD check --as-cran` |
|---|---|---|---|---|
| With stanli, mpoly 1.1.2.900 | 817 | 0 | 1 | OK |
| As from CRAN: no stanli, mpoly 1.1.2 | 771 | 0 | 14 | OK |

The checks used `--no-tests --no-manual`, with CRAN's incoming checks off; the
tests ran separately against the installed copies. `main` was green on CmdStan
beforehand.

**install_stanli().** Run for real into an empty library with no CRAN mirror
set: 7 s for stanli and its four dependencies, all as binaries (R 4.6, arm64
macOS), and stanli then sampled a model. Not tried on Windows or Linux.

**Density.** `lp__` equals `pdvnorm(log = TRUE)` at the draws of 60 random
problems: 1 to 3 equations, 1 to 4 variables (some named `g` and `data`),
degree up to 4, `homo` both ways, half with a window. The worst relative error
is 8.3e-14. Another 60 after stanli became optional: 2.1e-10, for a system
whose Gram matrix has condition number 1e10 at those draws; next 1.1e-12.

**Against CmdStan.** 8000 draws, 8 chains one after another, default sampler
settings. Times are elapsed seconds of a second call, so CmdStan's exclude
compiling:

| Target | CmdStan | stanli | Ratio |
|---|---|---|---|
| Circle, sd .05 (template) | 4.58 | 0.31 | 15 |
| Circle, sd .005 (template) | 19.03 | 3.19 | 6 |
| Sphere (template) | 5.46 | 0.46 | 12 |
| Cubic, w = 2 (template) | 4.18 | 0.34 | 12 |
| Lemniscate (generated) | 3.75 | 0.24 | 16 |
| Sphere and plane (generated) | 8.43 | 0.47 | 18 |
| Circle and line, vector sd (generated) | 3.04 | 0.07 | 44 |

First calls on the three generated programs took CmdStan 10.8, 20.0, and
13.4 s. Effective sample sizes are alike. Of 37 moments (squares, |x|, |xy|,
`lp__`), the largest difference is 1.68 Monte Carlo standard errors.

**Installation.** 3.6 s and 1.5 MB, against 233 s (36 models, empty cache,
other jobs running) and 95 MB for `main`.

**Hard cases.** `x^100 - 1` systems, a squared circle, a crossing, an
overdetermined system, a degree-10 Lissajous curve, and domain noise each took
under 1 s. With coefficients near 1e14, both backends gave the same summaries
for the same seed, in 23.5 s and 2.8 s.

**Not fixed.** `(x - 1)^3` at sd 1e-5 still hangs, as it does with CmdStan
(both were stopped after more than 75 s; stanli also after 276 s for
`noise = "none"`). At sd 1e-3 it takes 0.3 s, against 2.6 s.

**Reproducibility.** `set.seed()` and `seed` both reproduce runs, an explicit
`seed` leaves R's stream alone, and 8 cores give the same draws as 1.

**QuickJSR (found after merging).** stanli compiles models with V8 where it is
installed, and otherwise with QuickJSR. This machine has V8, so the runs above
used it. `R CMD check` hides V8, and with its tests on, it crashed R in
QuickJSR 1.10.0 (the earlier checks used `--no-tests`). With stanli alone:

| Engine | Result |
|---|---|
| V8 8.2.0 | 5 of 5 processes compiled and sampled 15 of 15 models |
| QuickJSR 1.10.0 (installed, and built from source) | 9 of 9 processes failed on the first model: "Ill-formed program" for a valid model, or a crash |
| QuickJSR 1.11.0 (CRAN binary, and built from source) | 6 of 6 processes compiled and sampled 15 of 15 models |

253 more models through `rvnorm()` on 1.11.0 ran without a failure. QuickJSR
1.8.1 and 1.9.0 do not build under R 4.6 and were not tested. stanli 0.47.0
accepts 1.8.1 and later, and `install.packages("stanli")` keeps an old copy, so:

- `install_stanli()` also updates a QuickJSR older than 1.11.0;
- `rvnorm()` stops with a message if it would compile with an older one;
- `DESCRIPTION` suggests `QuickJSR (>= 1.11.0)`.

Real runs of `install_stanli()` on libraries holding 1.10.0, with and without
stanli, updated it and then sampled. `R CMD check --as-cran` with tests: OK with
1.11.0 (871 expectations, no skips), and OK with 1.10.0 (825, with the 13 tests
that sample skipped). Worth reporting to stanli, which could require 1.11.0.

## 4. Open items

- **Merged** into `main` on 2026-12-30, before `isobandf`; the version is now
  1.0.0. stanli is young (0.47.0) and moves quickly, and it has one maintainer.
- **CRAN submission.** Expect a NOTE that stanli is not in a mainstream
  repository. The tests take about 140 s in total without stanli, half of it in
  the slowest fifth of `test-rvnorm-domain.R`; CRAN will want less, so skip the
  slow ones there.
- **`docs/`** (the pkgdown site) still describes CmdStan. Rebuild it.
- **README figures** still come from CmdStan draws. Re-knit them.
- **CI** has not run with these changes; it runs on pushes to `main` and on
  pull requests.
