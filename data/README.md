# Data inputs

This repository ships the directory layout the scripts expect, not the data.
Input datasets are not redistributed, and most of the derived datasets are too
large for a code repository. The derived datasets that the analysis scripts
read are in the Zenodo data record named in the main README; they unpack into
`data/store/` and `results/`.

`data/INPUTS.csv` lists every input file the pipeline was run on, with its
size and MD5 checksum.

Licence terms are summarised from the providers' sites. Entries marked
**verify** should be checked against the provider before reuse; nothing here
replaces the provider's own terms.

## Inputs staged in this repository (`data/external/`)

| Path | Content | Source | Version used | Licence / redistribution | Used by |
|---|---|---|---|---|---|
| `built/built_<year>.tif`, `built/GHS_BUILT_S_E2025_GLOBE_R2023A_54009_1000_V1_0.tif` | Built-up surface per 1-km cell, Mollweide, epochs 1995-2025 (the files for 1995-2020 are the GHSL epoch rasters under short names) | European Commission JRC, Global Human Settlement Layer, GHS-BUILT-S | R2023A | CC BY 4.0 | `paurban.data.papanel.R`; the 2000 raster is the grid template and land mask of `paurban.data.settlement.R` and the pressure stages |
| `GHS_POP/GHS_POP_E2000_GLOBE_R2023A_54009_1000_V1_0/` | Residential population per 1-km cell, 2000 | JRC, GHS-POP | R2023A | CC BY 4.0 | `paurban.data.pa.population.pressure.R` |
| `GHS_SMOD/GHS_SMOD_E2000_GLOBE_R2023A_54009_1000_V2_0/` | Degree of urbanisation, 2000; class 30 is the urban centre | JRC, GHS-SMOD | R2023A V2-0 | CC BY 4.0 | `paurban.data.pa.urban.proximity.R` |
| `light/Harmonized_DN_NTL_<year>_*.tif`, `light/DN_NTL_2013_simVIIRS.tif` | Harmonized annual nighttime lights, 1992-2018, 30 arc-seconds. Staged by `paurban.data.external.R` from `<database>/nightlight/Xuecao-Li/9828827/` | Li, Zhou, Zhao & Zhao (2020), *Scientific Data* 7, 168; figshare 9828827 | v2 | CC BY 4.0 | `paurban.data.papanel.R`, `paurban.data.pa.light.pressure.R` |
| `TO_USE/*.csv` | Country indicators by year: GDP, GDP growth, political stability, population growth, rule of law, state capacity, employment in agriculture, liberal political institutions; `to_add.csv` holds environmental expenditure, conservation funding and purchasing power | Compiled by the authors from the sources cited in the Methods of the paper | values for 2000 | Per source (**verify**) | `paurban.data.countryvars.R` |
| `polity5/p5v2018.xls` | Polity5 annual time series | Center for Systemic Peace, Polity5 Project | p5v2018 | Free for academic use (**verify** redistribution) | `PSG.twfe.interactions`, `PSG.moderators.permutation`, `PSG.moderators.splits` |
| `pathreat.data.merge.unmatched.fst` | Pixel-level file of protected and eligible unprotected land with site covariates. Staged by `paurban.data.external.R` from the companion project | Built by https://github.com/eliascis/pathreat (see below) | see below | Not redistributable: embeds WDPA attributes and licensed layers at pixel level | `paurban.data.padonors.R`, `paurban.data.papanel.R`, `SG.selection.fig` |

## Input read in place (`PAURBAN_DATABASE_ROOT`)

| Path | Content | Source | Version used | Licence / redistribution | Used by |
|---|---|---|---|---|---|
| `built-up/DLR-WSF/WSFevolution_cog.tif` | World Settlement Footprint Evolution: year of first detection of settlement, 1985-2015, 30 m | German Aerospace Center (DLR), Earth Observation Center; Marconcini et al. (2021), *GI_Forum* 1, 33-38; Marconcini et al. (2020), *Scientific Data* 7, 242 | release of 2021-11-01 | CC BY 4.0 | `paurban.data.settlement.R` |

## Inputs from the companion project (`PAURBAN_PATHREAT_ROOT`)

The pixel-level maps of protected areas and of eligible unprotected land are
prepared by the companion project, release v1.0.1
(https://doi.org/10.5281/zenodo.23108161). Its `data/README.md` documents the
underlying sources: the World Database on Protected Areas of February 2026,
GADM 4.1 country boundaries, Natural Earth subnational units, terrestrial
biomes and the site covariates.

| Path in the companion project | Content | Built by | Used by |
|---|---|---|---|
| `data/store/pathreat.data.merge.unmatched.fst` | Pixel-level file described above | `pathreat.data.merge.unmatched.R` and the stages before it | `paurban.data.external.R` |
| `data/store/pathreat.data.matching.manifest.Rds` | Strata of country, biome and, in four large countries, first-level administrative unit | `pathreat.data.matching.R` | `paurban.data.external.R`, `paurban.data.padonors.R` |
| `data/store/pathreat.data.wdpa.union.poly.gpkg` | WDPA attribute table; only the site identifier and the ownership type are read | `pathreat.data.wdpa.union.R` | `paurban.data.PSG.R` |
| `data/store/pathreat.data.countries.gpkg` | Country boundaries (GADM 4.1) | `pathreat.data.countries.R` | `PSG.by-country`, `PSG.by-hotspot`, `SG.donors.fig` |
| `data/external/Biomes/biome_moll.shp` | Terrestrial biomes | input of the companion project | `PSG.by-country`, `SG.donors.fig` |
| `data/store/pathreat.data.hotspots.raster.tif`, `data/external/hotspots_wgs84.gpkg` | Biodiversity hotspots (36) | `pathreat.data.hotspots.R`; input of the companion project | `PSG.by-hotspot` |

The file this study was run on was built on 2026-03-24, before the public
release of the companion project. Release v1.0.1 reproduces every column of it
that this pipeline reads; six threat-index columns that it does not read
differ. `data/INPUTS.csv` gives the checksum of the file used.

The World Database on Protected Areas (UNEP-WCMC and IUCN,
protectedplanet.net) does not permit redistribution in whole or in part, and
GADM is free for academic use without redistribution (**verify** current
wording of both). Neither is included here or in the data record, which
carries only the identifiers and designation years of protected areas.

## Derived datasets

| File | Content | Produced by | In the data record |
|---|---|---|---|
| `data/store/paurban.data.countryvars.fst` | Country variables and indices | `paurban.data.countryvars.R` | no; rebuilt in seconds |
| `data/store/paurban.data.settlement.grid.<year>.tif` | Settled share per 1-km cell, 31 years | `paurban.data.settlement.R` | no; 1.4 GB |
| `data/store/paurban.data.padonors.rds` | Cells of every PA and of its comparison areas | `paurban.data.padonors.R` | no; on request (derived from PA boundaries) |
| `data/store/paurban.data.pa.*.fst` | Pressure measures around each PA | `paurban.data.pa.*.R` | yes |
| `data/store/paurban.data.papanel.parquet` | The PA-level panel | `paurban.data.papanel.R` | yes, without four WDPA attributes |
| `results/paurban.analysis.papanel.*.gaps.fst`, `…placebos.fst`, `…weights.fst` | Fit outputs | the fit scripts and `papanel.sdid.settlement.growth` | yes |
| `data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst` | The pair panel | `paurban.data.PSG.R` | yes, without four WDPA attributes |
