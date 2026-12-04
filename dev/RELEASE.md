# decontX Release Checklist (Bioconductor)

Bioconductor releases twice a year, ~April and ~October. Check the
current release schedule and **freeze dates** each cycle:
https://bioconductor.org/developers/release-schedule/

## Version scheme

Bioconductor x.y.z: **odd y = devel** (e.g. 1.5.z), **even y = release**
(e.g. 1.4.z). z increments with each change and resets at release. The
y bumps at release time are performed by Bioconductor on their side;
we only bump z in devel.

## Remotes

Development happens on GitHub; Bioconductor's git server is the release
authority. Ensure the `bioc` remote exists:

```
git remote add bioc git@git.bioconductor.org:packages/decontX
```

## Pre-freeze checklist (start ~1 month before the freeze)

1. Sync `devel` with `bioc/devel`; resolve any divergence.
2. Run `make check-full` and `make bioccheck` locally (or inspect the weekly
   CI BiocCheck run).
3. Triage every ERROR/WARNING/NOTE into a fix plan (GitHub issues);
   fix; re-run; land fixes via PRs to `devel`.
4. Run `/security-review` on the release branch diff.
5. Refresh the precomputed full-data articles in `vignettes/articles/`
   on `devel`, so the new release branch carries them to the release
   site (ADR-0007, #141). Install this checkout (the target stops if
   the installed decontX isn't the version in DESCRIPTION), then run
   `make knit-article FILTER=<name>` (or, before that shared target
   exists, the `knitr::knit()` call in the header of each source) for
   each `<name>.Rmd.orig`, look over the results and figures, and
   commit the `.Rmd` files and `-figures/` folders. Each knit downloads
   its data and takes several minutes.
6. Run `Rscript dev/check-decontpro-fit.R` with this checkout installed.
   It fits a simulated 184-ADT panel and stops if decontPro removes a
   share of the counts outside 10% to 25% (ADR-0011, #153). Run it too
   after any change to rstan, StanHeaders or `inst/stan/shrinkage.stan`.
7. Update `NEWS.md` with a section for the new release version.
8. Bump `Version:` in DESCRIPTION (z increment) and push `devel` to
   both GitHub and `bioc/devel`. Bioconductor cuts the release branch
   from `bioc/devel`, not from GitHub: anything not pushed there by the
   freeze misses the release (decontX 1.12.0 was cut from 1.11.34
   while GitHub `devel` was at 1.11.39, #155). Before the freeze,
   `git fetch bioc && git show bioc/devel:DESCRIPTION | grep Version`
   should give the version on GitHub `devel`.

## At release

- Bioconductor creates the new `RELEASE_X_Y` branch. Add/track it:
  `git fetch bioc && git checkout -b RELEASE_X_Y bioc/RELEASE_X_Y`
- Bioconductor also bumps `bioc/devel` to the next odd y (for example
  1.13.0). Merge `bioc/devel` into a branch from `devel`, keep its
  version, then set z to 1 (1.13.1) and open a PR to `devel`; once it
  is merged, push `devel` to `bioc/devel`. Until then `bioc/devel` and
  GitHub `devel` diverge.
- In that PR, NEWS opens with the new version (1.13.1) and says which
  version the release was cut from. Any sections for devel versions
  after the cut (1.11.35 and up when the release was cut from 1.11.34)
  move under it. Bioconductor's release announcement takes only the
  NEWS entries above the previous release's x.y.0
  (`biocViews::getPackageNEWS()`), so entries left under those
  versions would be missing from the next announcement.
- Local devel checks now need the new devel Bioconductor, often on
  R-devel, and their own library: the old devel library is the release
  library from here on, and BiocCheck there warns that y should be
  even. Point this clone's untracked `.Renviron` (`R_LIBS_USER`) at the
  new library.
- Only bug fixes go to the release branch afterwards (z bumps on both
  branches, cherry-picked or fixed twice — never merge devel into
  release).

## Post-release

- Check the official build report for decontX (release AND devel):
  https://bioconductor.org/checkResults/
  The nightly Bioc build report is the source of truth; CI BiocCheck is
  only the early-warning system.
- Confirm the landing page shows the new version:
  https://bioconductor.org/packages/decontX
- Push the new `RELEASE_X_Y` branch to GitHub if it isn't there yet. The
  push runs the pkgdown workflow, which rebuilds the release site at
  https://campbio.github.io/decontX/ once `bioconductor.org/config.yaml`
  names the new release and the Bioconductor docker image for the branch
  is published (re-run it from the Actions tab if the push came first).
  Confirm the root shows the new version and that `/dev/` still
  works.
- Run the dev/AUDIT.md dependency/deprecation audit for the new devel cycle.
