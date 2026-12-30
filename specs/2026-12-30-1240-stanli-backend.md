# vnorm — Sampling with stanli Instead of CmdStan

**Purpose:** Record of the trial David asked for: "make a branch ... where we
test out rebasing this project on stanli". Covers the design, what changed for
users, the validation, and what is left to decide.

**Repository:** `dkahle/vnorm`, branch `stanli` (local; not pushed), off
`main` at `0b4a210`.
**Commits:** `0c70f72` (backend), `dcd8baf` (README, CI).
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
imports of cmdstanr, instantiate, and digest. New imports: stanli and
posterior, which `$draws()` needs.

The templates did two more things, which the generated programs now do:

- **Partials.** Templates returned `dgx`, `dgy`, ... and took `ndg` from them.
  Generated programs expanded |grad g|^2 into one polynomial, whose terms
  cancel near singular points. They now write `dg<var>` and
  `ndg = sqrt(dgx^2+dgy^2)`.
- **Any variable name.** Remapping to x/y/z hid clashes with the program's own
  names (`g`, `si`, `J`) and with Stan's reserved words (`data`, `lower`,
  `int`). `stan_var_names()` appends `_v` to such names, and
  `restore_var_names()` undoes that in the output. stanli's parser decides what
  is reserved, so there is no list to maintain.

## 2. What changes for users

| | CmdStan | stanli |
|---|---|---|
| `pre_compiled`, `user_compiled` | Choose a compiled model | Ignored, with a warning |
| `compile_stan_code()`, `remove_stan_files()` | Manage compiled models | Do nothing, with a warning |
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

**Tests.** Every file passes, 804 expectations, with one skip (`skip_on_cran()`
under a direct run). `R CMD check --no-tests --no-manual` gives Status: OK, and
the tests ran separately against the installed copy. `main` was green on
CmdStan beforehand.

**Density.** `lp__` equals `pdvnorm(log = TRUE)` at the draws of 60 random
problems: 1 to 3 equations, 1 to 4 variables (some named `g` and `data`),
degree up to 4, `homo` both ways, half with a window. The worst relative error
is 8.3e-14.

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

## 4. Open items

- **Merge or not.** stanli is young (0.47.0) and moves quickly. vnorm would
  depend on one maintainer's r-universe package; cmdstanr is not on CRAN
  either.
- **The deprecated functions and arguments** could be removed outright, since
  vnorm is not on CRAN.
- **`docs/`** (the pkgdown site) still describes CmdStan. Rebuild it on merging.
- **README figures** still come from CmdStan draws. Re-knit on merging.
- **CI** has not run with these changes; it runs on pushes to `main` and on
  pull requests.
