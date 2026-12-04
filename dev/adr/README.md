# Architecture Decision Records

This directory is the durable record of structural decisions in decontX.
It is append-only: decisions are never edited after acceptance — a change
of course is a new ADR that marks the old one superseded.

## When an ADR is required

ADRs are for decisions that are **hard to reverse** or that **future
contributors will question**: dependency changes (anything touching
DESCRIPTION Imports/LinkingTo), module/file structure, S4 interface or
class design, changes to the Stan model, and build/deploy machinery.
Routine choices (naming a helper, fixing a bug, adding a test) do not
get ADRs.

Process: propose via a GitHub issue, draft from `template.md` (the
`adr-author` skill helps), land via PR. The maintainer approves.
Numbering is sequential, zero-padded to four digits.

## Index

| # | Title | Status | Date |
|---|---|---|---|
| [0001](0001-record-architecture-decisions.md) | Record architecture decisions | Accepted | 2026-09-18 |
| [0002](0002-migrate-initialization-to-scrapper.md) | Migrate cluster initialization from scater/scuttle to scrapper | Accepted; seed check superseded by 0009 | 2026-09-21 |
| [0003](0003-remove-celda-dependency.md) | Remove the celda dependency and invert the celda/decontX relationship | Proposed | 2026-09-22 |
| [0004](0004-container-agnostic-core.md) | Separate a container-agnostic core from the decontX and decontPro methods | Proposed | 2026-10-27 |
| [0005](0005-multi-container-methods.md) | Add Seurat, AnnData and ExperimentSubset methods that return the same class | Proposed | 2026-10-27 |
| [0006](0006-decontpro-arguments.md) | Rename decontPro's arguments to camelCase and expose its fit controls | Accepted | 2026-11-11 |
| [0007](0007-pkgdown-site.md) | Publish a pkgdown site on GitHub Pages with release and development versions | Accepted | 2026-11-20 |
| [0008](0008-drop-plyr-and-reshape2.md) | Drop plyr and reshape2 from Imports | Accepted | 2026-11-08 |
| [0009](0009-raise-scrapper-floor.md) | Raise the scrapper floor to 1.5 | Accepted | 2026-11-10 |
| [0010](0010-declare-base-imports.md) | Declare stats, grid and utils in Imports | Accepted | 2026-11-10 |
| [0011](0011-decontpro-stick-breaking-simplex.md) | Write decontPro's simplex transform into the Stan model | Accepted | 2026-12-03 |
