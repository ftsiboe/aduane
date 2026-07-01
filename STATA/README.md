# STATA — QUAIDS demand-system toolkit (replication)

Ancillary Stata code for the `aduane` project's demand-system work. It is the
Stata counterpart of the package's R QUAIDS pipeline (`R/quaids-*.R`) and is
**excluded from the R package build** via `.Rbuildignore`.

## Layout

```
STATA/
  ado/    user commands (.ado)
  mata/   Mata source (.mata) and compiled libraries (.mlib)
  help/   help files (.sthlp)
  dlg/    dialog files (.dlg)
  quaidstools_setup.do   session bootstrap (adds everything to the adopath)
```

## Quick start

Only the first-party `quaidstools*` files are tracked in this repo. The
third-party `quaids`/`quaidsce`/`wquaids` families and the Tauchmann
dependencies are **not** redistributed here (see Licensing below) — install them
first from their official channels:

```stata
do "STATA/install_stata_dependencies.do"   // one-time, fetches deps
do "STATA/quaidstools_setup.do" "STATA"    // adds quaidstools to adopath
help quaidstools
```

## Command families

**`quaidstools` — the project toolkit** (assimilated from
`data-raw/scripts/final_quaidstools_ft.do`, split one program per file):

| Program | File | Role |
|---|---|---|
| `quaidstools` | `ado/quaidstools.ado` | main eclass estimation command |
| `nlsurquaidstools` | `ado/nlsurquaidstools.ado` | `nlsur` function evaluator |
| `quaidstools_tauch` | `ado/quaidstools_tauch.ado` | Tauchmann (2010) censored-share correction |

Renames applied during assimilation: `QuaidsTools` → `quaidstools`,
`nlsurQuaidsTools` → `nlsurquaidstools`, `QuaidsTools_Tauch` →
`quaidstools_tauch`. Windows `\\` paths were changed to `/` for portability.
The estimator still posts `e(cmd)="quaids"` and reuses the `quaids` backend and
postestimation below (`_quaids__delta`, `quaids_estat`, `quaids_p`), so those
names are intentionally left unchanged.

**`quaids` — Poi's Almost Ideal / Quadratic AIDS backend** (the engine the
toolkit builds on):
`ado/quaids.ado`, `ado/quaidsFT.ado` (Tsiboe's 2013 variant),
`ado/nlsurquaids.ado`, `ado/nlsur__quaids.ado`,
`ado/quaids_estat.ado`, `ado/quaids_p.ado`,
`mata/_quaids__utils.mata` (contains `_quaids__delta` + the elasticity/coef
engine) and `mata/lquaids.mlib` (compiled).

**`quaidsce` — censored QUAIDS** (a distinct estimator, included for reference):
`ado/quaidsce.ado`, `ado/quaidsce_estat.ado`, `ado/quaidsce_p.ado`,
`ado/nlsur__quaidsce.ado`, `mata/utils__quaidsce.mata`, `mata/lquaidsce.mlib`.

**Dialog wrappers** (third-party): `ado/wquaids.ado`, `ado/wquaids_db_ini.ado`,
`ado/awquaids2.ado`, `ado/asdbsave_wquaids.ado`, `dlg/wquaids*.dlg`.

## External dependencies

`quaidstools_tauch` requires community commands: **`cmp`, `mdraws`, `mvnp`,
`matdelrc`, `pcorr`** (`ssc install <name>`). The setup do-file warns if any are
missing. The core `quaidstools` estimation does not need them.

## Provenance & licensing

Only the first-party files are committed to this repository:
`ado/quaidstools.ado`, `ado/nlsurquaidstools.ado`, `ado/quaidstools_tauch.ado`,
`quaidstools_setup.do`, and this README (© Francis Tsiboe, GPL-3, per the repo
license). The `quaidstools` estimator merely *calls* the `quaids` backend at
runtime; it does not copy it.

The following are **third-party code and are not redistributed here** (they are
`.gitignore`d; obtain them via `data-raw/scripts/install_stata_dependencies.do`):

| Files | Author(s) | Source | Terms |
|---|---|---|---|
| `quaids`, `quaidsFT`, `quaids_p`, `quaids_estat`, `nlsurquaids`, `nlsur__quaids`, `lquaids.mlib`, `_quaids__utils.mata`, `quaids*.sthlp` | Brian P. Poi, StataCorp LP | *Stata Journal* st0268 (2012, SJ 12(3):433–446); update up0041 (2013, SJ 13(3)) | © StataCorp LLC. Copying allowed **with attribution to the author and the Stata Journal**, but **written permission from StataCorp is required to place electronic copies on publicly accessible websites/fileservers.** |
| `quaidsce`, `quaidsce_estat`, `quaidsce_p`, `nlsur__quaidsce`, `utils__quaidsce.mata`, `lquaidsce.mlib`, `quaidsce*.sthlp` | Juan C. Caro, Juan Carlos Salgado, Grace Melo, José Alberto Molina | SSC (censored QUAIDS; builds on Poi's `quaids` + Shonkwiler–Yen 1999) | No open license stated → all rights reserved; contact authors before redistributing. |
| `wquaids`, `wquaids_db_ini`, `awquaids2`, `asdbsave_wquaids`, `wquaids*.dlg`, `wquaids.sthlp` | Abdelkrim Araar, Sergio Olivieri, Carlos Rodríguez-Castelán | World Bank / DASP-style dialog tools | No open license stated → contact authors before redistributing. |

`quaidsFT.ado` is a Tsiboe-modified copy of Poi's `quaids` and is therefore a
derivative of StataCorp-copyrighted code — it is treated as third-party and is
not committed.

To bundle any of these publicly, obtain written permission: StataCorp
(`quaids`), and the respective SSC / World Bank authors (`quaidsce`, `wquaids`).

**Citation (required even for permitted local use):** Poi, B. P. 2012. Easy
demand system estimation with quaids. *Stata Journal* 12(3): 433–446.
