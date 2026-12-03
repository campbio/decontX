# ADR 0011: Write decontPro's simplex transform into the Stan model

## Status

Accepted (2026-12-03)

## Context

Issue #153 reports that `decontPro()` on the same CITE-seq data removes
about 15% of the ADT counts with decontX 1.10.0 and about 96% with
1.12.0, with a much worse ELBO in 1.12.0 (-0.59M against -2.35M). The
NEWS for 1.10.0 to 1.11.34 says results are unchanged.

The decontX code is not the cause; the Stan version that compiles the
model is. In `inst/stan/shrinkage.stan`, `r` (the native ADT profile of
each cell type) is declared `array[K] simplex[N]`. Stan maps a simplex
to N - 1 unconstrained values with a built-in transform, and that
transform changed:

- Up to Stan 2.36 (Stan Math 5.0) it was a centred stick-breaking
  transform, `z_k = inv_logit(y_k - log(N - k))`.
- stan-dev/math PR #3171 (merged 2025-04-28, first released in Stan 2.37
  / Stan Math 5.1.0, September 2025) replaced it with the inverse
  isometric log-ratio (ILR) transform, `softmax(sum_to_zero_constrain(y))`,
  without keeping the old one under another name.
- On CRAN, StanHeaders went from 2.32.10 straight to 2.39.1, so the
  Bioconductor builders moved from one transform to the other. The
  1.10.0 binary was compiled with stanc 2.32.2, 1.12.0 with stanc 2.39.0.

The two transforms have the same Jacobian up to a constant, `sum(log(r))`,
so the posterior doesn't change. The fit does, because decontPro uses
ADVI, which isn't invariant to the parameterization: it fits a Gaussian
on the unconstrained scale, its optimization path depends on that scale,
and decontPro reports the constrained mean of the approximation
(`@sim$est`).

Evidence (2026-12-03, macOS arm64, R 4.6.1, rstan 2.32.7). The
simulation has 184 ADTs, 9 cell types and 800 cells, with about 1000
counts per cell and empty droplets, like the #153 data; 18% of its
counts are contamination. "Removed" is the share of all counts not in
`decontaminated_counts`.

| Build | Simplex | Removed | Final ELBO |
|---|---|---|---|
| Bioconductor binary 1.10.0 | stick-breaking (Stan 2.32) | 15.2% | -312,119.545 |
| 1.12.0, StanHeaders 2.39.1 | ILR | 95.7% | -1,858,785 |
| 1.10.0 source, StanHeaders 2.39.1 | ILR | identical to 1.12.0 | |
| 1.12.0, StanHeaders 2.32.10 | stick-breaking (Stan 2.32) | 15.2% | -312,119.545 |
| 1.12.0 model with `r` stick-broken by hand, StanHeaders 2.39.1 | stick-breaking | 15.2% | -312,119.545 |
| devel 1.11.42 (fixed starts, #148) | ILR | 90.9% | -1,815,376 |
| devel 1.11.42 + this ADR's model, seeds 12345 / 1 / 2 | stick-breaking | 14.9 / 14.6 / 15.0% | -312,180 / -312,120 / -312,425 |

On a 2000-cell subsample of the 10x PBMC 10k data (17 ADTs, real empty
droplets), the 1.10.0 binary removes 17.5% (ELBO -1,832,695), devel
18.7% (-1,884,718), and devel with this ADR's model 17.5% (-1,833,354).
On the cord blood data of the vignette (13 ADTs, no empty droplets) the
two transforms agree: 7.1% against 6.6%.

Large panels are hit hardest because of how the model's background
enters the likelihood: `OC[m] * background[n, m]`, a share of the
droplet's total for each ADT, with no profile across the ADTs. Its start
of 1e-2 per ADT puts N% of each droplet's counts in the background at
the first step (184% with 184 ADTs, 17% with 17). With the ILR
transform, ADVI stays near that background-heavy start: 84% of the
simulation's counts end up as background.

The "results unchanged" checks missed the change because they compared
commits with the same installed StanHeaders. The change came from the
toolchain, so it reaches every user of a new build, including anyone who
rebuilds 1.10.0 today.

## Decision

We will write Stan 2.36's centred stick-breaking transform into
`shrinkage.stan`, so that the fit no longer depends on how the installed
Stan implements `simplex`:

- A `functions` block defines `stick_breaking_simplex(y)`, the transform
  exactly as Stan Math 5.0 computes it, and
  `stick_breaking_log_abs_det(y)`, the log absolute Jacobian determinant
  in the same order of operations.
- The parameter `array[K] simplex[N] r` becomes
  `array[K] vector[N - 1] r_free`. `r` moves to `transformed parameters`
  as `array[K] simplex[N] r`, computed from `r_free`, so Stan still
  checks that it is a simplex and still reports it in `@sim$est`.
- The model block adds the Jacobian with
  `target += stick_breaking_log_abs_det(r_free[k])` for each cell type.
  The likelihood, the priors and the other parameters are unchanged.
- `.decontProInits()` starts `r_free` at 0, a K x (N - 1) matrix, which
  the centred transform maps to the uniform profile, the start #148 chose
  for `r`.

The Jacobian helper must not end in `_jacobian`. stanc 2.37 and later
treat such a function as a Jacobian function, which may only be called
in `transformed parameters`, and refuse the model.

Alternatives considered:

- **Require StanHeaders < 2.37.** Building 1.12.0 against StanHeaders
  2.32.10 restores the 1.10.0 fit exactly, but CRAN serves only the
  current StanHeaders (2.39.1.1), so the Bioconductor builders couldn't
  install decontX. It remains a workaround for a user who builds from
  source.
- **Use the `jacobian +=` statement on Stan 2.36 and later.** stanc 2.32
  rejects it, and one `.stan` file is compiled by whatever stanc is
  installed. Choosing between two model files would need custom
  `configure` logic and two sets of generated files, and rstantools
  compiles every file in `inst/stan`. For ADVI, `target +=` in the model
  block gives the same density: the two differ only when an algorithm
  leaves out the Jacobian, as `optimizing()` does, which decontPro
  doesn't use.
- **Keep the ILR transform and tune ADVI** (`tol_rel_obj`, `eta`). No
  setting is known to recover the fit; in #153, `tol_rel_obj = 0.001`
  with 1.12.0 didn't finish within an hour, against 7 minutes with
  1.10.0.
- **Keep the ILR transform and start the background lower.** Starting
  `background` and `background_mean` at 1e-4 instead of 1e-2 gave 56.8%
  removed on the simulation: better, but still far from 18%.
- **Change how the background enters the model** (for example, give it a
  profile across ADTs). That changes the method itself and its results
  on every panel, and needs its own evidence and ADR. It is out of scope
  here.

## Consequences

`decontPro()` results change for every user: on large panels from a
mostly-background fit back to the 1.10.0 level, and slightly on small
ones (PBMC: 18.7% to 17.5% removed). They don't return to the exact
1.10.0 numbers on devel, because #148 replaced the random start of `r`
with a fixed one. NEWS says so, and names the Stan change as the cause
of the shift between 1.10.0 and 1.12.0. No arguments or outputs change; `r_est`
is still read from `r`.

The fit no longer depends on how Stan transforms a simplex. It still
depends on Stan's other built-in transforms (the bounds on `delta`,
`background` and the means), which a future Stan could also change. Two
checks guard against that and against this fix being undone:

- A unit test maps fixed `r_free` values through the package's compiled
  model with `rstan::constrain_pars()`, on a fit of the existing small
  fixture, and compares them with the stick-breaking formula.
- A script in `dev/` fits the 184-ADT simulation (2 to 3 minutes, too
  slow for the test suite) and reports the removed share and the ELBO.
  It is run whenever the Stan toolchain or the model changes, and before
  a Bioconductor release.

The generated files `src/stanExports_shrinkage.*` are regenerated. The
transform adds K x (N - 1) scalar operations per gradient, small next to
the N x M likelihood terms; on the simulation, a fit took 158 seconds
with it and 160 without.

The fix goes to devel, which becomes Bioconductor 3.25 (1.13.x), and is
ported to the release branch `RELEASE_3_24` (1.12.x), so that users of
the current release get it (maintainer, 2026-12-03). On `RELEASE_3_24`
it reproduces 1.10.0's numbers exactly, since that branch still starts
`r` at random and the hand-written transform matches Stan 2.32 to every
printed digit. How devel's change reaches the Bioconductor devel branch
depends on the release sync in #155.

Two suggestions from #153 are out of scope. More of ADVI's settings
(`tol_rel_obj`, `eta`, `algorithm`) stay unexposed: `"fullrank"` can't
run at decontPro's size, and nothing shows that changing the others
improves a fit. A warning when most counts are removed is #156.

decontPro isn't used by celda or singleCellTK, so they are unaffected.
