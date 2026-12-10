# PA-Urban: protected areas and settlement expansion

Analysis code and estimates for

> Vincent, C., Rondinini, C. & Cisneros, E. *Protected areas slow settlement expansion worldwide.* Manuscript under review (2026).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25033817.svg)](https://doi.org/10.5281/zenodo.25033817)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

## What the study does

The study estimates how the designation of terrestrial protected areas (PAs)
between 2001 and 2015 changed the growth of human settlements inside them,
worldwide. Each PA is compared with its own synthetic control: a weighted
combination of up to 100 comparison areas of the same size on unprotected land
in the same country and biome ("pseudo-PAs"), fitted on the PA's settlement
growth before designation with a ridge-augmented synthetic control. The effect
is the gap between a PA and its synthetic control, summed over PAs and
post-designation years, reported as an area and as a share of the settlement
growth of the synthetic controls. The study then describes how this effect
varies across countries, PA types, biodiversity hotspots, development pressure
around each PA and national political and economic context.

## What this repository contains

| Path | Content |
|---|---|
| `code/` | The pipeline in R: data stages, synthetic-control fits, analyses, figures and tables |
| `results/` | The estimates behind every figure and table as CSV, with an index in `results/MANIFEST.csv` |
| `data/README.md` | The input datasets: source, version, licence and where each one goes |
| `paurban.pipeline.pdf` | Diagram of the pipeline, drawn by `code/paurban.pipeline.R` |
| `renv.lock`, `SESSIONINFO.txt` | R and package versions |

Input datasets are not redistributed. The derived datasets (the PA-level
panel, the fitted synthetic controls and the PA-level pressure measures) are
archived separately: https://doi.org/10.5281/zenodo.25032595.

## Pipeline

Every script is run from the repository root and sources
`code/paurban.config.R`, which holds the paths, the grid, the sample
definitions, the estimand (`pascm_summed_gap()`) and the figure conventions.
File names follow `paurban.data.*.R` for data stages and
`paurban.analysis.*.R` for everything else. Below, `PSG` stands for
`pascm.pseudopanel.settlement.growth` and `SG` for
`papanel.scm.settlement.growth`.

### 1. Data stages

| Script | Purpose |
|---|---|
| `paurban.data.external.R` | Stages the pixel-level file of protected and unprotected land from the companion project and the nighttime-light rasters, with checksums |
| `paurban.data.countryvars.R` | Country variables for 2000 and four composite indices |
| `paurban.data.settlement.R` | Warps the World Settlement Footprint Evolution raster to annual settled shares on the 1-km grid |
| `paurban.data.padonors.R` | For each PA, up to 100 comparison areas of the same number of cells on eligible unprotected land |
| `paurban.data.pa.population.pressure.R`, `…pa.light.pressure.R`, `…pa.urban.proximity.R` | Population, nighttime lights and distance to the nearest urban centre around each PA in 2000 |
| `paurban.data.papanel.R` | The PA-level panel: built-up area, lights and settlement extent of every PA and comparison area, 1985-2025 |
| `paurban.data.PSG.R` | The pair panel: each fitted PA and its synthetic control. Runs after the fit |
| `paurban.data.deposit.restore.R` | Restores WDPA attributes in the deposited datasets (see below) |

### 2. Synthetic-control fits

| Script | Outcome |
|---|---|
| `paurban.analysis.SG.R` | Annual settlement growth (the main outcome), with in-space placebos and the donor weights |
| `paurban.analysis.papanel.scm.lights.R`, `…scm.built.R` | Nighttime lights and built-up area (complementary outcomes) |

### 3. Figures, tables and their data

Scripts are `code/paurban.analysis.<name>.R`; data files are
`results/paurban.analysis.<name>.csv`.

| Exhibit | Script | Data |
|---|---|---|
| Fig. 1 | `SG.fig` | A: `SG` (rows with estimator `ascm`, group `all`, basis `pooled`, weight `equal`); B: `SG.summed` |
| Fig. 2 | `PSG.by-country`, `PSG.by-hotspot` | `PSG.by-country`, `PSG.by-hotspot` |
| Fig. 3 | `PSG.ownership-hotspots.fig` | A: `PSG.twfe.by-ownership`; B: `PSG.by-hotspot.groups` |
| Fig. 4 | `PSG.twfe.interactions` | `PSG.twfe.interactions` (rows with `display_in_figure`) |
| Fig. 5 | `PSG.pressure.slopes` | `PSG.pressure.slopes` (rows with `row_type` `fitted_line`) |
| Fig. S1 | `SG.selection.fig` | `SG.selection` |
| Fig. S2 | `SG.donors.fig` | `SG.donors` (weights; the cells need the donor pool) |
| Fig. S3 | `SG.fig`, `PSG.by-cohort`, `PSG.figure-support` | `SG`, `SG.support`, `PSG.by-event-time` |
| Fig. S4 | `papanel.scm.complementary.fig`, `PSG.appendix-groups` | `papanel.scm.complementary` |
| Fig. S5 | `PSG.access-proximity.fig` | `PSG.twfe.accessibility`, `PSG.urban.proximity`, `PSG.national-vs-local` |
| Fig. S6 | `PSG.pressure-quintiles.fig` | `PSG.population.pressure`, `PSG.light.pressure` |
| Fig. S7 | `PSG.twfe.by-iucn-management-and-size`, `PSG.appendix-groups` | `PSG.twfe.by-iucn-management-and-size` |
| Fig. S8 | `PSG.by-hotspot`, `PSG.appendix-groups` | `PSG.by-hotspot` |
| Fig. S9 | `SG.descriptives`, `SG.donors.baseline` | `SG.trajectories`, `SG.donors.baseline` |
| Fig. S10 | `papanel.estimators.settlement.growth` | `papanel.sdid.settlement.growth.event`, `papanel.pooled.settlement.growth.event` |
| Fig. S11 | `PSG.placebo`, `PSG.figure-support` | `PSG.placebo.draws`, `PSG.placebo` |
| Fig. S12 | `PSG.twfe.interactions`, `PSG.figure-support` | `PSG.twfe.interactions`, `PSG.samples` |
| Fig. S13 | `PSG.moderators.splits` | `PSG.moderators.distributions` |
| Fig. S14 | `PSG.moderators.permutation`, `PSG.figure-support` | `PSG.moderators.permutation` |
| Fig. S15, S16 | `PSG.moderators.splits`, `PSG.appendix-groups` | `PSG.moderators.splits` |
| Table S1 | `SG.descriptives` | `SG.sample-flow`, `SG.descriptives` |
| Table S2 | `PSG.twfe` | `PSG.twfe` |
| Table S3 | `PSG.samples` | `PSG.samples` |
| Table S4 | `PSG.by-hotspot` | `PSG.by-hotspot.groups` |
| Table S5 | `PSG.prefit`, `SG.to2012` | `PSG.prefit`, `SG.to2012` |
| Table S6 | `PSG.by-cohort` | `PSG.by-cohort` |
| Table S7 | `papanel.estimators.settlement.growth`, with `papanel.sdid.settlement.growth` and `papanel.pooled.settlement.growth` | `papanel.estimators.settlement.growth` |
| Table S8 | `PSG.contrasts` | `PSG.contrasts` |
| Table S9 | `PSG.moderators.splits` | `PSG.moderators.splits` |

The headline estimate is in `PSG.avoided`. Areas are totals over the cells of
a PA, in square metres unless a column name says otherwise.

## Reproducing the results

There are four levels, each needing more inputs than the one before.

1. **From this repository alone.** Six scripts draw figures and tables from
   the CSV files in `results/`: `PSG.access-proximity.fig`,
   `PSG.ownership-hotspots.fig`, `PSG.pressure-quintiles.fig`,
   `PSG.figure-support`, `PSG.appendix-groups` and
   `papanel.estimators.settlement.growth`.
2. **From the data record.** Unpack the two zip files of the data record into
   the repository root. The analysis scripts then run, with the exceptions
   below. Four ledgers record a checksum of an input file
   (`input_pseudopanel_md5`, `light_fingerprint`, `pressure_fingerprint`,
   `proximity_fingerprint`); these columns change when the scripts are run
   from the data record, and the estimates do not.
   - Three scripts group PAs by a WDPA attribute (`PSG.twfe.by-ownership`,
     `PSG.twfe.by-iucn-management-and-size`, `PSG.contrasts`), and
     `PSG.samples` counts those groups. They run after the attributes have
     been restored from a WDPA download, as described in the data record:

     ```
     PAURBAN_WDPA_GDB=/path/to/WDPA_Feb2026_Public.gdb Rscript code/paurban.data.deposit.restore.R
     ```

   - Four scripts need inputs that are not in the data record and are covered
     by level 4 only: `PSG.by-country` draws its map on the country boundaries
     of the companion project; `PSG.by-hotspot`, `SG.selection.fig` and
     `SG.donors.fig` read the cells of each PA and of its comparison areas.
     The three `paurban.data.pa.*` stages build the pressure measures from
     those cells; their output is in the data record.
   - `PSG.twfe.interactions`, `PSG.moderators.permutation` and
     `PSG.moderators.splits` also read the Polity5 file
     `data/external/polity5/p5v2018.xls`, available from the Center for
     Systemic Peace.
3. **Refitting the synthetic controls.** With the data record in place, the
   three fit scripts run from the PA-level panel, and `paurban.data.PSG.R`
   rebuilds the pair panel (it needs the restored attributes and the WDPA
   union file of the companion project).
4. **From the raw inputs.** `data/README.md` lists every input. The
   pixel-level file of protected and unprotected land and its strata are built
   by the companion project, https://github.com/eliascis/pathreat (release
   v1.0.1, https://doi.org/10.5281/zenodo.23108161): run its data stages up to
   `pathreat.data.merge.unmatched.R` and `pathreat.data.matching.R`, then the
   data stages here in the order of the table above. The settlement warp takes
   about four hours on 16 cores.

Two environment variables locate what lies outside the repository; both can
also be set in an untracked file `paurban.local.env` in the repository root.

| Variable | Default | Content |
|---|---|---|
| `PAURBAN_PATHREAT_ROOT` | `../pathreat` | Clone of the companion project with its data |
| `PAURBAN_DATABASE_ROOT` | `data/external/database` | Folder holding the nighttime-light and WSF rasters |

## Software

R 4.6.1 with the packages in `renv.lock`; `SESSIONINFO.txt` records the
session and the GDAL, GEOS and PROJ versions. Restore the package library with

```r
install.packages("renv")
renv::restore()
```

CRAN keeps binaries only for the current version of each package, so locked
versions that have since been superseded are built from source. On macOS and
Windows this needs C++ and Fortran compilers and the system libraries of `sf`,
`terra` and `arrow`. Without them, install current binaries of the superseded
packages and restore the others at the locked versions:

```r
options(pkgType = "binary")
locked <- vapply(renv::lockfile_read("renv.lock")$Packages, function(p) p$Version, "")
cran <- available.packages(type = "binary")[, "Version"]
superseded <- names(locked)[names(locked) %in% names(cran) & locked != cran[names(locked)]]
superseded <- setdiff(superseded, "renv")
install.packages(superseded, type = "binary")
renv::restore(exclude = superseded)
```

This route was tested on macOS (arm64) on 2026-12-09 in a fresh clone with
the data record unpacked. It installed 41 packages at a newer version than
the locked one, among them `fixest`, `arrow`, `terra` and `sf`. With the
Polity5 file in place, 26 analysis scripts ran from the data record and
reproduced the estimates in `results/` and the tables exactly, and their
figures render identically; the HTML copy of one regression table differs in
markup only.

The data stages also call the GDAL command-line tools (`gdalwarp`,
`gdal_translate`, `gdalbuildvrt`, `gdalinfo`, `gdaltransform`; version 3.13
was used). The analysis scripts do not.

## Citation

Please cite the paper and the archived version of this repository; see
`CITATION.cff`. Zenodo concept DOI (always the latest release):
`10.5281/zenodo.25033817`. The snapshot submitted with the manuscript is release
`v1.0.1`; each release has its own version DOI, listed on the Zenodo record.

## Licence

Code and the estimates in `results/` are released under the MIT licence (see
`LICENSE`). The derived datasets in the data record are licensed under CC BY
4.0. Input datasets remain under the licences of their providers.

## Contact

Claire Vincent (corresponding author) or Elías Cisneros; see the author
affiliations in the paper.
