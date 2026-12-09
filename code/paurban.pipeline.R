## paurban.pipeline.R
##
## Renders the DAG for the whole pipeline -- the paurban.data.*.R scripts AND
## the paurban.analysis*.R scripts that consume the panel, through to the
## exhibits and manuscript. Run from the project root;
## output is written there.

library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

dot <- "
digraph pipeline {

  # NO concentrate=true. It was inherited from an earlier version of this
  # diagram, and it merges
  # edges that share an endpoint into one trunk: a_pixel's three out-edges were
  # drawn as a single solid line to a junction below the Stage-2 cluster, which
  # destroyed the per-edge styling and made the light branch look like it came
  # from somewhere else. Graphviz documents the feature as incomplete.
  graph [rankdir=LR, fontname='Helvetica', bgcolor='white',
         nodesep=0.30, ranksep=0.60, pad=0.25, newrank=true,
         splines=spline, outputorder=edgesfirst]

  node  [shape=box, style='filled, rounded', fontname='Helvetica',
         fontsize=10, margin='0.06,0.04', color='#2c3e50', penwidth=1.2]

  edge  [color='#7f8c8d', arrowsize=0.65, penwidth=0.9]

  # ===== RAW INPUTS =====
  subgraph cluster_raw {
    label='Raw inputs'
    labeljust='l'
    style='dashed'
    color='#bdc3c7'
    fontname='Helvetica'
    fontsize=10
    fontcolor='#7f8c8d'

    raw_unmatch [label='pathreat.data.merge.unmatched.fst\\n127,314,386 rows x 70 cols\\npixel universe of protected and unprotected land\\n(sister project, read-only)',
                 fillcolor='#fdf2e9']
    raw_matchman [label='pathreat.data.matching.manifest.Rds\\ncompleted matching contract + input fingerprint\\n(sister project, read-only)',
                  fillcolor='#fdf2e9']
    raw_wdpaown [label='pathreat.data.wdpa.union.poly.gpkg\\nSITE_ID -> OWN_TYPE from the owning WDPA registry\\n8 original categories, queried read-only\\n(sister project, read-only)',
                 fillcolor='#fdf2e9']
    raw_hotspots [label='pathreat.data.hotspots.raster.tif\\n+ hotspots_wgs84.gpkg (36 ordered hotspot IDs/names)\\n1-km Mollweide membership raster + canonical polygons\\n(sister project, read-only)',
                  fillcolor='#fdf2e9']
    raw_countryvec [label='pathreat.data.countries.gpkg\\nproject Mollweide country boundaries\\nmap context only (sister project, read-only)',
                    fillcolor='#fdf2e9']
    raw_built   [label='built/built_{1995..2020}.tif\\n+ GHS_BUILT_S_E2025\\n7 GHSL epochs, 1-km Mollweide',
                 fillcolor='#fdf2e9']
    raw_pop     [label='GHS_POP E2000\\nresidential population\\n1-km Mollweide',
                 fillcolor='#fdf2e9']
    raw_smod    [label='GHS_SMOD E2000 (R2023A V2-0)\\nDegree of Urbanisation classes\\n1-km Mollweide, on the project grid',
                 fillcolor='#fdf2e9']
    # One node per file, not a single TO_USE/*.csv box: these are nine
    # separately curated sources with different provenance, and collapsing them
    # hid the fact that to_add.csv has a different shape from the other eight.
    # Label convention: filename -> the column it becomes in countryvars.fst,
    # which for the eight country-year files carries the baseline year.
    subgraph cluster_covars {
      label='data/external/TO_USE/   ISO3 x y1999-y2020, joined on gid_0'
      labeljust='l'
      style='dashed'
      color='#d7ccc0'
      fontname='Helvetica'
      fontsize=9
      fontcolor='#a1887f'

      # width is a MINIMUM, so the widest label (Liberal_political_...) sets the
      # real width and the rest pad up to it -- a flush column instead of nine
      # centred boxes with ragged edges.
      node [fontsize=9, fillcolor='#fdf2e9', width=3.5]

      raw_cov_gdp  [label='GDP.csv  ->  GDP']
      raw_cov_grow [label='GDP_growth_rate.csv  ->  GDP_growth']
      raw_cov_stab [label='Political_stability.csv  ->  Political_stab']
      raw_cov_ppop [label='Pop_growth_rate.csv  ->  Pop_growth_rate']
      raw_cov_rule [label='Rule_of_law.csv  ->  Rule_of_law']
      raw_cov_scap [label='State_capacity.csv  ->  state_cap']
      raw_cov_agri [label='Employment_in_ag_total.csv  ->  Employ_agr']
      raw_cov_libe [label='Liberal_political_institutions_clean.csv  ->  Liberal']

      # Different shape from the eight above: no year columns, one row per
      # ISO3, so it is joined flat rather than at the baseline year.
      raw_cov_add  [label='to_add.csv  ->  Exp_env, Total_GEF, GBF_GEF,\\nTotal_GBF_GEF, PPP_avg\\n(time-invariant, one row per ISO3)']

      # NOTE: the vertical order of these nine is graphviz's, not this file's.
      # All nine sit at one rank and all nine edges converge on s_covar, so
      # mincross is free to order them however it minimises crossings -- and it
      # reshuffled them when an in-edge of s_covar changed. Both of the
      # usual fixes were tried and neither reaches mincross here: an invisible
      # chain with constraint=false is ignored outright, and one with the
      # constraint left on (paired with rank=same to stop it spilling into nine
      # ranks under rankdir=LR) reorders them differently but no more correctly.
      # Left alone deliberately: every label names its own file, so an arbitrary
      # order is legible, and a hack that does not work is worse than none.
    }
    raw_light   [label='Harmonized_DN_NTL_{1992..2018}.tif\\nLi et al. 2020, DN 0-63, 27 annual epochs\\ncalDMSP to 2013 / simVIIRS from 2014\\nWGS84 30 arc-sec (OFF-GRID: needs warping)',
                 fillcolor='#fdf2e9']

    # The one raw source that is NOT staged into data/external/. It is a single
    # 5.7 GB file in the shared research database and was centralised there
    # precisely to stop project trees holding their own copies; external.R
    # fingerprints it in place instead. Pixel value is the YEAR of first
    # detection, which is why it cannot simply be averaged -- see s_settle.
    raw_wsf     [label='WSFevolution_cog.tif\\nWSF Evolution, DLR 2021, 31 annual epochs 1985-2015\\npixel value = YEAR of first detection, 0 = never settled\\n(0 is also the declared NoData -- it is NOT a gap)\\nWGS84 30 m, 5.7 GB, read IN PLACE from the database\\n(OFF-GRID: needs warping)',
                 fillcolor='#fdf2e9']

    # Staged copy of the pixel universe. Three consumers stream it: the donor-pool
    # stage, the PA-level panel and the site-selection figure.
    a_unmatch   [label='pathreat.data.merge.unmatched.fst (copy)\\n+ unmatched.manifest.Rds\\nstaged in data/external/ by external.R\\n127,314,386 rows — streamed, never held whole',
                 fillcolor='#d4e6f1']

    # The source stays in place, but its manifest is now a required input to
    # settlement.R rather than a terminal provenance note.
    a_wsfman    [label='paurban.data.wsf.manifest.Rds\\nsource fingerprint — the raster is NEVER copied\\nrequired gate for settlement.R',
                 fillcolor='#d4e6f1']

    # ===== COUNTRY VARIABLES: DRAWN AS AN INPUT, NOT AS A STAGE =====
    # It has no UPSTREAM dependency in this pipeline: countryvars.R reads the
    # nine CSVs above and nothing else, at a fixed year. Its fst is merged onto
    # the PA panel in papanel.R on gid_0 at build time. The settlement-growth
    # pseudopanel then copies all 17 treated-PA fields to both fitted-outcome
    # arms; its moderator consumers read only that FST. So countryvars.R must
    # run BEFORE the panel stage.
    s_covar [label='paurban.data.countryvars.R\\nvalue at a FIXED year (2000),\\nthe same for every country;\\nreads only TO_USE/*.csv',
             fillcolor='#fdebd0']
    a_covar [label='paurban.data.countryvars.fst\\n+ .manifest.Rds (validated output fingerprint)\\n237 countries x 18 cols, one row each\\nGDP2000 .. Liberal2000 + 5 time-invariant\\n+ 4 composite indices (POL_cap, POL_rule, DEV, PRESS)\\nmerged onto the PA panel by gid_0, at the data stage',
             fillcolor='#d4e6f1']
  }

  # ===== NO CONFIG NODE =====
  # paurban.config.R is deliberately NOT drawn. Every executable data/analysis
  # entrypoint sources it; sourced helpers inherit that environment. Its node
  # therefore had an edge to nearly every script and carried no routing
  # information. The standalone renderer is the documented exception.

  # ===== STAGE 1: STAGING =====
  subgraph cluster_base {
    label='Stage 1: freeze the inputs'
    labeljust='l'
    style='dashed'
    color='#27ae60'
    fontname='Helvetica'
    fontsize=10
    fontcolor='#27ae60'

    s_snap  [label='paurban.data.external.R\\ncopy + MD5 fingerprint\\nunmatched pixel file and nightlights staged\\nWSF fingerprinted in place',
             fillcolor='#d5f5e3']
  }

  # ===== STAGE 2: SETTLEMENT =====
  subgraph cluster_layers {
    label='Stage 2: settlement extent on the project grid'
    labeljust='l'
    style='dashed'
    color='#2980b9'
    fontname='Helvetica'
    fontsize=10
    fontcolor='#2980b9'

    # Does NOT use ensure_on_grid(): that helper is single-band, and this source
    # has to be reclassified to 31 virtual bands and warped as one stack so the
    # 5.7 GB file is read about once instead of 31 times.
    s_settle [label='paurban.data.settlement.R\\n31 annual layers; WSF source manifest REQUIRED\\nreclassify to a CUMULATIVE mask per year\\n(settled iff 0 < value <= y), then -r average\\n-> settled share of the cell\\n\\n-srcnodata None: 0 is a real value, not a gap\\n-ovr NONE: the overviews were built on YEAR\\nvalues, so resampling them corrupts the mask\\nwarps EVERY LAND TILE using GHSL built_2000 land mask\\ntiles cache-guarded by source/geometry contracts\\n\\nQC vs a materialised native-res reference\\n(support 78N/60S is TIGHTER than light 65S)',
              fillcolor='#d6eaf8']
  }

  # The artifact of s_settle: the settled share of any 1-km cell on land, which
  # is what the PA-level donor surface needs.
  a_setgrid [label='paurban.data.settlement.grid.<year>.tif\\n31 annual mosaics ON THE PROJECT GRID, in data/store\\n+ settlement.grids.manifest.Rds: WSF + land-mask\\nfingerprints, years, geometry, per-layer MD5 and warp QC\\nDURABLE, not scratch: the PA branch validates these\\nNA outside 78N/60S is WSF support, not a gap',
             fillcolor='#d4e6f1']

  # ===== THE PA-LEVEL BRANCH =====
  # Everything inside it is keyed on a PA or one of its pseudo-PAs. It reads the
  # unmatched universe, raw built/light rasters, settlement mosaics and
  # countryvars. Its downstream analysis nodes remain visually flat.
  subgraph cluster_pabranch {
    label='PA-LEVEL BRANCH — unit is a PA or one of its 100 pseudo-PAs, never a pixel'
    labeljust='l'
    style='dashed,filled'
    color='#d35400'
    fillcolor='#fdf5ef'
    fontname='Helvetica'
    fontsize=10
    fontcolor='#d35400'
    penwidth=1.5

    # ===== THE PA-LEVEL DONOR POOL =====
    # It reads the staged unmatched universe with its manifest and pathreat's
    # completed matching manifest.
    #
    # Its unit is a PA, not a pixel, and the unit choice is
    # load-bearing: 1,724 PAs span 2-6 strata (46.8% of eligible treated pixels), so
    # anything keyed on the PA-s-stratum is ambiguous for nearly half the treated
    # area and a stratum-parallel build would visit those PAs twice.
    s_padon [label='paurban.data.padonors.R\\n\\nMASKED registry: 28,708 PAs / 6,065,047 px / 670 strata\\n(raw treat==1 gives 29,348 / 6,188,450 / 754 --\\n640 of those PAs have ZERO eligible pixels)\\n\\nDonors are GROWN, not drawn: walk offsets outward in\\n(distance, dr, dc) order collecting ELIGIBLE cells until\\nexactly N are held, capped at 1.5 x r0. Ineligible cells\\nDEFORM THE BOUNDARY instead of rejecting the candidate.\\n\\nparallel over PAs (never strata), seeded per chunk',
             fillcolor='#fadbd8', fontsize=11, penwidth=1.8]

    a_padon [label='paurban.data.padonors.rds + .manifest.Rds\\nONE uncompressed RDS, a nested list\\npool_cells[[pa]][[donor]] = vector of GHSL cell ids\\n28,708 PAs x up to 100 donors, exactly N cells each\\n+ pa / donor frames and spec (mask, seed, caveats)\\n—\\nfill is a LATTICE ratio, NOT mult^-2\\ndonors OVERLAP: demand ~8.45x supply, see jaccard_*\\nstratum-matched AT THE CENTRE only',
             fillcolor='#d4e6f1', fontsize=11, penwidth=1.6]

    # A PA-LEVEL COVARIATE BRANCH, not an estimator input. It uses the exact
    # focal footprints already attested by padonors, then measures population
    # outside those footprints. The artifact joins to fitted outcomes only in a
    # downstream reporting consumer, so no path leads from it into s_pascmg.
    s_papress [label='paurban.data.pa.population.pressure.R\\nEXACT outside-PA lattice ring from pa_cells\\n0--50 km\\nGHS-POP 2000 valid cells define population support\\nbuilt_2000 supplies GRID GEOMETRY ONLY\\nneighbouring PA land retained\\nNO panel build or SCM refit',
                fillcolor='#fadbd8', fontsize=11, penwidth=1.8]

    a_papress [label='paurban.data.pa.population.pressure.fst + .manifest.Rds\\n28,708 rows = one 50-km ring per focal PA\\nring cell/support counts + total population\\n+ mean residents per supported 1-km cell\\nsource fingerprints + exact ring contract',
                fillcolor='#d4e6f1', fontsize=11, penwidth=1.6]

    # A third PA-level covariate stage beside the two pressure stages. It reads
    # the same attested focal footprints and no fitted artifact.
    s_paurban [label='paurban.data.pa.urban.proximity.R\\nGREAT-CIRCLE distance from pa_cells\\nto the nearest GHS-SMOD 2000 urban-centre cell (class 30)\\ncell centres via closed-form inverse Mollweide; s2 nearest neighbour\\nNOT grid distance: the grid is equal-area, not equidistant\\nNO panel build or SCM refit',
                fillcolor='#fadbd8', fontsize=11, penwidth=1.8]

    a_paurban [label='paurban.data.pa.urban.proximity.fst + .manifest.Rds\\n28,708 rows = one per focal PA\\nminimum, mean, median and maximum distance in km\\nsource fingerprints + projection and nearest-neighbour checks',
                fillcolor='#d4e6f1', fontsize=11, penwidth=1.6]

    s_papan [label='paurban.data.papanel.R\\n\\nunion surface: 66,466,919 distinct cells\\n608,651,547 cell slots summed, 65 layers\\n\\none (n_cells x n_donors) POSITION MATRIX per PA,\\nso a layer collapses in one colSums() per PA\\n\\nn/n_built/n_light/n_settlement carried SEPARATELY from\\noutcome SUMS; analysis uses y = s after the support gate\\nNA mask asserted CONSTANT across years, layer by layer\\ns_settlement_1985 asserted EQUAL to panel year 1985 —\\nsame raster by two code paths',
             fillcolor='#fadbd8', fontsize=11, penwidth=1.8]

    a_papan [label='paurban.data.papanel.parquet + .manifest.Rds\\nTHE PA-LEVEL PANEL — one artifact, no registry to join\\n2,883,932 units x 41 years = 118,241,212 rows\\nunit = a PA (arm 1) or one of its donors (arm 0)\\nunit_id = pa_uid * 101 + donor_idx, PA at + 0\\nEVERY unit attribute RIDES ON THE PANEL (41x repeated)\\nincl. ALL 17 COUNTRY COLUMNS, merged here on gid_0\\n— but gid_0 is the CENTRE cell of a donor: 0.09% of donors\\nsit in another country than their PA (144 vs 139)\\n—\\nYEAR AXIS: 1985-2025\\nSTORED OUTCOME SUMS: built + light + settlement stock\\nsettlement_growth is NOT stored: derive within unit_id from 1986\\nload_papanel_sample enforces complete unit support, keeps\\nPA groups with enough surviving donors, then returns y = s\\ncross-sectional use needs filter(year ==) or unit_id clustering\\nDONORS OUT-DEVELOP THEIR PAs (pixel-weighted): built 3.2x,\\nsettlement 3.5x, light 1.5x —\\nmatched on stratum and area only, never on covariates',
             fillcolor='#d4e6f1', fontsize=11, penwidth=1.6]

  }


  # ===== ANALYSIS =====
  # The analysis nodes stay flat. The unit of observation is documented on each
  # upstream artifact and by the dependency edges into its consumers.


    # THREE FITTED OUTCOMES ON THE PAPER PATH: settlement growth, the main
    # outcome, and nighttime lights and built-up area as complementary ones.
    # Every fitting script writes a gap database that its consumers read. Each
    # PA arrives with its own ~100 pseudo-PAs and the fit is PER PA.
    s_pascm    [label='paurban.analysis.papanel.scm.lights.R\\nFITS ONLY — no aggregation, no exhibit\\nRIDGE-AUGMENTED SCM, lights only\\nONE FIT PER PA against ITS OWN ~100 pseudo-PAs\\n9,579 PAs x 134 countries, exact QP (solve.QP)\\nthe ridge is IDENTIFICATION: 100 donors vs ~17\\npre-years leaves an 83-dim face of optima\\n—\\nIN-SPACE PLACEBOS, per-PA inference: each pseudo-PA\\nrefitted AS IF designated at the same date against the\\nREMAINING donors, through the IDENTICAL path — lambda_a\\ncross-validation included, because a placebo fitted by\\na cheaper rule is not a draw from the same null\\n~100 extra fits per PA: ~10 min, against 6 s without',
                fillcolor='#fdebd0', style='filled,rounded,dashed']


    # THE SAME ESTIMATOR ON THE OTHER PA-LEVEL OUTCOME. A plain sibling, not a
    # robustness rung: the sample cuts, the ridge and the placebo procedure are
    # the lights pair's, and what changes is the AXIS. Built-up is observed at 7
    # epochs against lights' 27 annual years, so a PA carries 2 to 5
    # pre-treatment periods instead of a median 17, fixed by its cohort.
    s_pascmb   [label='paurban.analysis.papanel.scm.built.R\\nFITS ONLY — no aggregation, no exhibit\\nRIDGE-AUGMENTED SCM, built-up area only\\n10,271 PAs x 134 countries, EPOCH axis k -5..+4\\n2-5 pre-treatment epochs, FIXED BY COHORT\\nQP SCALED by mean(diag(Y0.Y0)) — exact, and\\nrequired: m2 puts Dmat at ~1e10 and solve.QP\\nfails 15% of PAs unscaled',
                fillcolor='#fdebd0', style='filled,rounded,dashed']


    s_pascmcomp [label='paurban.analysis.papanel.scm.complementary.fig.R\\nACTIVE SI REPORTING CONSUMER — NO SCM REFIT\\nreads built-up + lights gaps/diagnostics\\n+ treated-PA 2000 baseline and matching stratum\\nlive baseline + good pre-fit screens\\nequal-PA augmented-SCM gap paths\\n1,000 matching-stratum bootstrap replications\\nPanel A: built-up epochs; Panel B: annual lights',
                 fillcolor='#fdebd0', style='filled,rounded']


    # THE FLOW. Not a robustness rung on the stock and not a panel column: the
    # fitting script differences s_settlement within unit_id, which is EXACT
    # because n_obs is time-invariant within a unit (asserted before
    # differencing, with rectangularity and non-negativity). The stock is the
    # better LEVEL outcome; the flow is the better object for reading a trend,
    # because a monotone series has a mechanically persistent pre-trend that a
    # synthetic control matches rather than tests.
    s_pascmg   [label='paurban.analysis.papanel.scm.settlement.growth.R\\nFIT FEED: treated settlement stock > 0 in 2000\\n10,290 technically fitted PAs\\nno PA-size or 20-donor reporting cut in the fit\\nfull support + usable donor + pre/post coverage remain\\nseries 1986-2015: 1985 is the censored pre-record stock\\n—\\nWRITES annual gaps + donor placebos + ridge donor weights\\nunder one run_id\\n—\\ncf_negative: the flow of a ratchet cannot be negative\\nand the counterfactual is not constrained to be\\npositive. Reported, never enforced\\n—\\nuses the shared Frank-Wolfe QP optimality gate',
                fillcolor='#fdebd0', style='filled,rounded,dashed']

    s_pascmgsel [label='paurban.analysis.papanel.scm.settlement.growth.\\nselection.fig.R\\nMAIN SAMPLE: good pre-treatment fit only (9,341 PAs)\\narea-weighted PA + ridge-weighted pseudo-PA characteristics\\nversus ALL eligible untreated cells in the same 125 countries\\ncommon WSF support in 1985 / 1990 / 1995 / 2000\\nmeans divided by untreated-cell SD; no centering\\nDESCRIPTIVE site selection, not a designation effect',
                  fillcolor='#fdebd0', style='filled,rounded']

    s_pascmgfig [label='paurban.analysis.papanel.scm.settlement.growth.fig.R\\nreads PSEUDOPANEL PA ARM ONLY\\nMAIN SAMPLE: good pre-treatment fit only (9,341 PAs)\\nno PA-size or fitted-donor restriction\\nPanel A: matching-stratum block bootstrap, 1,000 reps\\nPanel B: summed gap as share of counterfactual,\\npascm_summed_gap(), matching-stratum block bootstrap\\nTHE TERMINAL-ANCHOR CHECK MATTERS MOST HERE:\\nthe 1986-2012 refit (to2012.R) is the sensitivity, NOT free —\\nit drops the 2013-2015 cohorts, not just their rows',
                 fillcolor='#fdebd0', style='filled,rounded']


    # This historical METHODS exhibit still refits one PA and is the only script
    # in the graph that opens padonors.rds for its geometry. The full fit now
    # writes a donor-weight ledger, but this one-PA refit remains an independent
    # reproducibility gate: it must recover the pseudopanel's gap_ascm / gap_scm
    # and embedded eff_donors_fit / w_max or halt. No downstream estimate reads
    # its illustrated-PA CSV, while the manuscript consumes the rendered PDF.
    s_pascmgdon [label='paurban.analysis.papanel.scm.settlement.growth.donors.fig.R\\nREFITS ONE main-sample PA to recover per-donor WEIGHTS\\nmain-sample gate is good pre-treatment fit only\\nGATED on reproducing the PSEUDOPANEL gaps exactly\\nmaps the PA + its ~100 pseudo-PAs over country/biome\\nboundary vectors read from the pathreat tree',
                 fillcolor='#fdebd0', style='filled,rounded,dashed']

    # THE HANDOFF ARTIFACTS, not byproducts: one row per PA-year over the FULL
    # realised k range, with the sample and spec labels riding on every row so the
    # consumer reports a sample it never selected. Unwindowed on purpose --
    # windowing here would cap what any future exhibit could ever show.
    #
    # INSIDE THE BOX because the handoff is internal to this branch: each is
    # written by the fitting script above it and read by downstream consumers.
    # Their terminal CSVs and figures are still flat, below.
    o_pascm_gap [label='paurban.analysis.papanel.scm.lights.gaps.fst\\nOUTCOME-ONLY GAP DATABASE — 258,633 rows\\n9,579 PAs x 27 years, k -26..+17\\ngap_ascm / gap_scm per PA-year\\n+ .scm.lights.diag.csv — ONE ROW PER PA, now carrying the\\nPER-PA PLACEBO INFERENCE: ratio (Abadie post/pre\\nRMSPE), n_placebo, placebo_ratio_med, p_ratio, p_neg\\np_neg is the ONE-SIDED test the hypothesis names;\\np_ratio counts a PA that BRIGHTENED as extreme too',
                 fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

    o_pascmb_gap [label='paurban.analysis.papanel.scm.built.gaps.fst\\nOUTCOME-ONLY GAP DATABASE — 71,897 rows\\n10,271 PAs x 7 epochs, k -5..+4\\ngap_ascm / gap_scm per PA-epoch\\n+ .built.diag.csv — ONE ROW PER PA, carrying the\\nlambda_w sensitivity refits (0.001 / 0.03)',
                  fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']


    o_pascmg_gap [label='paurban.analysis.papanel.scm.settlement.growth.gaps.fst\\nENRICHED internal fit handoff\\n10,290 PAs x 30 years = 308,700 rows\\nannual gaps + embedded per-PA fit diagnostics\\nn_cells, fitted donors, pre-fit, placebos, cf_negative, qp_gap\\nTHE PSEUDOPANEL IS ITS ONLY CONSUMER',
                  fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

    o_pascmg_plc [label='paurban.analysis.papanel.scm.settlement.growth.placebos.fst\\nDONOR-PLACEBO LEDGER under the observed fit run_id\\none row per PA x finite donor-placebo post gap\\nratio_valid identifies the subset used by existing PA tests\\nretained estimator diagnostic; no active reporting consumer',
                  fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

    o_pascmg_wgt [label='paurban.analysis.papanel.scm.settlement.growth.weights.fst\\nRIDGE DONOR-WEIGHT LEDGER under the observed fit run_id\\none row per fitted PA x pseudo-PA\\nnon-negative weights sum to one within PA\\nreconstructs n_donors / eff_donors / w_max exactly',
                  fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

    # A DATA STAGE THAT READS results/, INVERTING THE USUAL DIRECTION, and it
    # does so because the synthetic control is an ESTIMATED object. The fitting
    # script writes gaps and spatial donor weights but not the augmented fitted
    # outcome path, so the counterfactual has to be recovered rather than read.
    # The recovery is exact -- gap_asc was formed by the same subtraction -- and is VERIFIED
    # against cf_negative / cf_worst_neg, which were computed inside the fit off
    # a counterfactual this script never sees.
    s_dpascmg  [label='paurban.data.pascm.pseudopanel.settlement.growth.R\\nREBUILDS WHAT THE ESTIMATOR DISCARDED: each PA beside\\nits OWN fitted synthetic control, as a two-arm panel\\ncounterfactual = y - gap_ascm, VERIFIED against the\\ncf_negative / cf_worst_neg computed inside the fit\\n—\\nATTRIBUTES COME FROM THE PA AND RIDE ON BOTH ARMS:\\ncanonical 17 country fields + PA attributes + WDPA\\nown_type and lookup hash, validated within PA / country;\\nsource NA patterns retained\\n—\\nINHERITS EVERY EMBEDDED FIT DIAGNOSTIC, so all\\ndownstream fitted-outcome consumers use one interface.\\nThe THRESHOLDS are deliberately NOT baked in',
                fillcolor='#fdebd0', style='filled,rounded,dashed']

    o_pascmgpair [label='paurban.data.pascm.pseudopanel.settlement.growth.fst\\nPAIR PANEL + FITTED-OUTCOME INTERFACE\\n10,290 pairs x 2 arms x 30 years = 617,400 rows\\narm 1 = PA, arm 0 = synthetic control\\ngaps, diagnostics, PA attributes, own_type and all 17\\ncountry fields ride identically on both arms\\nTWFE + figures + moderators + country/hotspot variation + donor gate + avoided total\\nreporting thresholds are NOT baked into the data',
                  fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

    s_pascmgcty [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\nby-country.R\\nSUMMED-GAP ESTIMAND WITHIN EACH COUNTRY\\nsummed post-designation gap / summed counterfactual\\npascm_summed_gap() in the config; no regression\\n125 summed gaps; 124 positive-denominator percentages\\nstratum block bootstrap only when >=2 strata\\ncontinuous map centered at zero and saturated at +/-100%\\nNO significance shading, SCM refit or placebo input',
                   fillcolor='#fdebd0', style='filled,rounded']

    s_pascmghot [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\nby-hotspot.R\\nBY BIODIVERSITY HOTSPOT: map (Figure 4) + supplementary plot\\ngood pre-fit; plot: >=10 PAs + >=2 strata, BH-adjusted\\nsummed post-designation gap / summed counterfactual\\npascm_summed_gap() in the config; no regression\\nmatching-stratum block bootstrap, normal 95% intervals\\nfull membership in every intersected hotspot; NO SCM refit',
                    fillcolor='#fdebd0', style='filled,rounded']

    # A PURE REPORTING CONSUMER: the two arms already carry the annual flow and
    # the fit diagnostics needed to reproduce the main pre-fit screen. The
    # signed net sum retains negative PA-year contributions and is a fitted-
    # sample total rather than a population extrapolation.
    s_pascmgavoid [label='paurban.analysis.pascm.pseudopanel.settlement.growth.avoided.R\\nONE-ROW signed net avoided-expansion total\\nMAIN SAMPLE: good pre-treatment fit only\\nsum(synthetic - observed) over every k >= 0 PA-year\\nnegative contributions retained; no global extrapolation\\nalso as share of the summed counterfactual: THE HEADLINE\\npascm_summed_gap(); country block bootstrap, 1,000 reps\\ncaptures fitted-gap heterogeneity, NOT weight uncertainty\\nincludes unresolved WSF 2013-2015; NO REFIT',
                     fillcolor='#fdebd0', style='filled,rounded']

    # THE PAIR PANEL S FIRST CONSUMER: the primary is the PA-specific synthetic
    # gap regressed on post with pair FE. The older two-arm unit + global-year
    # DiD remains an explicitly labelled robustness. Both are shown with and
    # without the shared pre-fit screen.
    s_pascmgtwfe [label='paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.R\\nAPPENDIX ROBUSTNESS: nine pair-local gap regressions\\nfit universe / MAIN good pre-fit / size + donor sensitivities\\nmain sample + calendar-year / + country x year / + biome x year FE\\nmain sample + indicator for 2013-2015, common and\\ninteracted with post-designation\\ngap_ascm ~ post | pair_id, country-clustered\\nno SCM refit\\n—\\nTHE SE IS OPTIMISTIC AND THAT IS INHERENT: the\\nsynthetic control is a FITTED object entering as if it\\nwere data, so this ignores uncertainty in the weights',
                  fillcolor='#fdebd0', style='filled,rounded,dashed']

    o_pascmgtwfe [label='paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.{html,csv}\\nNINE PAIR-LOCAL COLUMNS: preferred sample + sensitivities + nested FE\\n+ two with an indicator for 2013-2015\\nCSV exposes coefficients and country-clustered CIs\\n+ pub/tables/tab.pascm.pseudopanel.settlement.growth.twfe.tex\\nAPPENDIX BODY FRAGMENT: main sample with pair, + year, + country x year effects,\\n+ indicator for 2013-2015 x post-designation',
                  fillcolor='#d4e6f1', color='#d35400', style='filled,rounded,dashed']

    s_pascmgint [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\ntwfe.interactions.R\\n17 country-median Low/High contrasts\\n+ 2 Polity5 partitions (median; democracy vs autocracy)\\nLow = at/below country median; High = above\\nsummed post-designation gap / summed counterfactual\\npascm_summed_gap() in the config; no regression\\nLow + High shares and High-Low contrast\\njoint country block bootstrap; nominal p-values\\nMAIN SAMPLE: good pre-treatment fit only\\nNO SCM or pseudopanel refit',
                  fillcolor='#fdebd0', style='filled,rounded']

    s_pascmgown [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\ntwfe.by-ownership.R\\nWDPA ownership groups with >= 10 PAs\\nsummed post-designation gap / summed counterfactual\\npascm_summed_gap() in the config; no regression\\nmatching-stratum block bootstrap, symmetric normal CI\\nMAIN SAMPLE: good pre-treatment fit only\\nNO cross-group test, SCM refit or pseudopanel rewrite',
                  fillcolor='#fdebd0', style='filled,rounded']

    s_pascmgownhot [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\nownership-hotspots.fig.R\\nMAIN-TEXT FIGURE from two ledgers; estimates nothing\\npanel A ownership types, panel B hotspot ecosystem groups\\nstops on different fit vintages',
                  fillcolor='#fdebd0', style='filled,rounded']

    s_pascmgaccess [label='paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.accessibility.R\\nfive global access quintiles; ties remain together\\nsummed post-designation gap / summed counterfactual\\npascm_summed_gap() in the config; no regression\\ncountry block bootstrap\\nMAIN SAMPLE: good pre-treatment fit only\\nNO SCM or pseudopanel refit',
                     fillcolor='#fdebd0', style='filled,rounded']

    s_pascmgpress [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\npopulation.pressure.R\\n50-km quintiles: summed gap in km2 + share of counterfactual\\npascm_summed_gap(); joint country block bootstrap\\nsingle 95% intervals with p-value fills\\nWald equality of the five shares + Q5-Q1 contrast\\nhigh-minus-low event-path diagnostic\\nMAIN SAMPLE: good pre-treatment fit only; NO SCM refit',
                     fillcolor='#fdebd0', style='filled,rounded']

    s_palight [label='paurban.data.pa.light.pressure.R\\nDATA STAGE: mean nighttime lights 2000\\nover the same 50-km outside-PA rings as population\\nring machinery duplicated, not shared',
               fillcolor='#d5f5e3', style='filled,rounded']

    s_palightan [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\nlight.pressure.R\\nsummed-gap share by ring-lights quintile\\njoint country bootstrap: equality + top-minus-bottom',
                 fillcolor='#fdebd0', style='filled,rounded']

    s_paurbanan [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\nurban.proximity.R\\nsummed-gap share by global quintiles of PA-mean distance\\nto the nearest urban centre; one rank per PA\\njoint country bootstrap and quintile equality test\\npooled row gated against the headline estimate',
                 fillcolor='#fdebd0', style='filled,rounded']

    s_paslope [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\npressure.slopes.R\\nMAIN-TEXT FIGURE on pressure around each PA\\nsummed-gap percentage as a line in log population,\\nlog lights and log travel time; country bootstrap\\nthree slopes adjusted as one family',
                 fillcolor='#fdebd0', style='filled,rounded']

    s_pacon [label='paurban.analysis.pascm.pseudopanel.settlement.growth.contrasts.R\\nFORMAL SUBGROUP CONTRASTS on joint stratum draws\\nmanagement / ownership vs rest / size',
             fillcolor='#fdebd0', style='filled,rounded']

    s_panvl [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\nnational-vs-local.R\\nnational economic moderators beside PA-level\\npopulation, lights and accessibility contrasts',
             fillcolor='#fdebd0', style='filled,rounded']

    s_paprefit [label='paurban.analysis.pascm.pseudopanel.settlement.growth.prefit.R\\nSENSITIVITY TO THE PRE-DESIGNATION FIT\\nstricter NRMSE and last-five-years rules, applied after the fit\\npost-gap on pre-gap across PAs',
                fillcolor='#fdebd0', style='filled,rounded']

    s_padesc [label='paurban.analysis.papanel.scm.settlement.growth.descriptives.R\\nTRANSPARENCY EXHIBITS, nothing estimated\\nsample flow / descriptives / raw trajectories\\nsupport at each event time',
              fillcolor='#fdebd0', style='filled,rounded']

    s_pasamp [label='paurban.analysis.pascm.pseudopanel.settlement.growth.samples.R\\nPAs and countries behind every analysis\\nassembled from the result ledgers, gated on the main sample',
              fillcolor='#fdebd0', style='filled,rounded']

    s_paperm [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\nmoderators.permutation.R\\nFAMILY-WISE TEST of the 15 displayed moderator contrasts\\ncountry profiles permuted; studentized difference primary\\nstep-down min-p + Holm + Benjamini-Hochberg',
              fillcolor='#fdebd0', style='filled,rounded']

    s_pasplit [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\nmoderators.splits.R\\ndistributions + median-split support\\nterciles (13) / quintiles + literature cutoffs (political 4)\\nPolity5 2000 at median and regime cutoffs',
               fillcolor='#fdebd0', style='filled,rounded']

    x_polity [label='data/external/polity5/p5v2018.xls\\nPolity5 annual series, Center for Systemic Peace\\nMD5-checked by its consumer', fillcolor='#eaeded', style='filled,rounded']

    s_pacoh [label='paurban.analysis.pascm.pseudopanel.settlement.growth.by-cohort.R\\nsummed-gap estimand by designation cohort and by event time\\nwith support: PAs, donor units, countries, cohorts\\ncountry block bootstrap; no refit',
             fillcolor='#fdebd0', style='filled,rounded']

    s_pabase [label='paurban.analysis.papanel.scm.settlement.growth.donors.baseline.R\\nsettlement in 2000 + growth 1986-2000:\\nPAs vs donor pools vs synthetic controls at stored weights\\ndonors carry NO baseline-settlement restriction',
              fillcolor='#fdebd0', style='filled,rounded']

    s_paplc [label='paurban.analysis.pascm.pseudopanel.settlement.growth.placebo.R\\npooled summed gap vs one stored donor placebo per PA, summed\\nreference distribution carries weight-fitting noise\\ndraws independent across PAs; no refit',
             fillcolor='#fdebd0', style='filled,rounded']

    s_pasdid [label='paurban.analysis.papanel.sdid.settlement.growth.R\\nBENCHMARK: synthetic DiD per PA on its own donor pool\\nsame sample and outcome as the augmented SC\\nexact unit and time weights; no placebos',
              fillcolor='#fdebd0', style='filled,rounded']

    s_papool [label='paurban.analysis.papanel.pooled.settlement.growth.R\\nBENCHMARK: cohort-level estimators on a common control pool\\nper-area outcome, donors collapsed to matching strata\\nfixed-effects DiD / cohort synthetic DiD (+ FE) /\\nsequential synthetic DiD / partially pooled SC\\ncountry-weight bootstrap',
              fillcolor='#fdebd0', style='filled,rounded']

    s_paest [label='paurban.analysis.papanel.estimators.settlement.growth.R\\nAPPENDIX EXHIBIT: every estimator tried, side by side\\nwith its pre-designation fit; estimates nothing',
             fillcolor='#fdebd0', style='filled,rounded']

    s_pa2012 [label='paurban.analysis.papanel.scm.settlement.growth.to2012.R\\nSENSITIVITY without WSF 2013-2015\\nrefits on 1986-2012 and ASSERTS the stored gaps return:\\nweights use pre-designation years only\\nreproduction gate on the full record first',
              fillcolor='#fdebd0', style='filled,rounded']

    s_pascmgtypes [label='paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.\\nby-iucn-management-and-size.R\\nfull-sample + separate IUCN Ia-IV / V-VI /\\nnot reported + four Pathreat PA-size groups\\nsummed post-designation gap / summed counterfactual\\npascm_summed_gap() in the config; no regression\\nmatching-stratum block bootstrap\\nMAIN SAMPLE: good pre-treatment fit only\\nNO cross-group test, SCM refit or pseudopanel rewrite',
                    fillcolor='#fdebd0', style='filled,rounded']


  o_pascmcomp [label='paurban.analysis.papanel.scm.complementary.csv\\n31 primary augmented-SCM event-time estimates\\nmatching-stratum bootstrap SEs + PA/country/stratum support\\n+ fig.papanel.scm.complementary.pdf\\nactive stacked supplementary figure',
                fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']


  o_pascmg   [label='paurban.analysis.papanel.scm.settlement.growth.csv\\nrealized screened series over full k support (-29..+14)\\nmatching-stratum bootstrap SEs + stratum support\\n+ main fig at -10..+10 with the summed-gap share panel\\n+ fig.papanel.scm.settlement.growth.full.pdf for appendix\\n+ .summed.csv: the summed estimate of panel B',
              fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

  o_pascmgavoid [label='paurban.analysis.pascm.pseudopanel.settlement.growth.avoided.csv\\nONE ROW: signed net ASCM sample total in m2 and km2\\ncountry-block se + 95% CI, seed and replicate count\\nfit_run_id + sample, exposure, PA-year and country metadata\\nfeeds abstract + Results total and uncertainty',
                   fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

  o_pascmgcty [label='paurban.analysis.pascm.pseudopanel.settlement.growth.by-country.csv\\n125 country summed gaps + 124 shares of the summed counterfactual\\nmatching-stratum bootstrap intervals where >= 2 strata + exact display metadata\\n+ fig.scm.effect.by.country.png — CONTINUOUS PERCENTAGE SHADING\\nactive main-text Figure 2 national variation map',
                  fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

  o_pascmghot [label='paurban.analysis.pascm.pseudopanel.settlement.growth.by-hotspot.csv\\nONE canonical 36-hotspot ledger: summed gaps + shares,\\nmatching-stratum bootstrap 95% + BH-adjusted intervals, p-values, categories,\\nPA/country/stratum/membership support + fit provenance\\n+ by-hotspot.groups.csv: 5 ecosystem groups + PAs outside hotspots\\n+ tab.pascm.pseudopanel.settlement.growth.by-hotspot.groups.tex\\n+ fig.pascm.pseudopanel.settlement.growth.by-hotspot.pdf (supplement, with the outside row)\\n+ fig.pascm.pseudopanel.settlement.growth.by-hotspot.map.png (Figure 4)\\nBOTH figures reload this same table',
                  fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

  o_pascmgdon [label='paurban.analysis.papanel.scm.settlement.growth.donors.csv\\n100 rows: one per pseudo-PA of the illustrated PA\\nw + centre_cell/x/y, r_final, mult, fill, donor_tier\\nindependent one-PA refit for the donor-geometry exhibit\\n+ fig.papanel.scm.settlement.growth.donors.pdf\\n+ .donors.clip.pdf: map and legend alone, as in the manuscript',
               fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

  o_pascmgsel [label='paurban.analysis.papanel.scm.settlement.growth.selection.csv\\n36 rows: 12 characteristics x PA / weighted pseudo-PA / untreated\\nraw means + untreated mean / SD + SD-scaled means\\n+ fig.papanel.scm.settlement.growth.selection.pdf\\nactive supplementary site-selection figure',
               fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']


  o_pascmgint [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\ntwfe.interactions.{csv,html}\\n17 country fields + 2 Polity5 partitions; 15 displayed\\nLow + High relative effects + formal High-Low contrasts\\n+ fig.pascm.pseudopanel.settlement.growth.\\ntwfe.interactions.contrasts.pdf (main text, differences)\\n+ twfe.interactions.pdf (supplement, Low and High effects)',
                 fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

  o_pascmgown [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\ntwfe.by-ownership.csv\\n7 ownership summed-gap shares\\n10-PA minimum; matching-stratum bootstrap + BH-adjusted CIs\\n+ fig.pascm.pseudopanel.settlement.growth.\\ntwfe.by-ownership.pdf\\n(single plot, no longer in the manuscript)',
                 fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

  o_pascmgownhot [label='fig.pascm.pseudopanel.settlement.growth.\\nownership-hotspots.pdf\\nmain-text Figure 3: ownership types and\\nhotspot ecosystem groups on one axis',
                 fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

  o_pascmgaccess [label='paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.accessibility.csv\\n5 global travel-time quintiles: summed-gap share, CI and support\\n+ fig.pascm.pseudopanel.settlement.growth.twfe.accessibility.pdf\\nstandalone coefficient plot',
                   fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

  o_pascmgpress [label='paurban.analysis.pascm.pseudopanel.settlement.growth.population.pressure.csv\\n50-km quintile summed gaps and shares + joint tests\\n+ .population.pressure.event.csv: country-bootstrap path\\n+ population.pressure.pdf (standalone quintiles)\\n+ population.pressure.event.pdf (replication diagnostic)',
                   fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

  o_pascmgtypes [label='paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.\\nby-iucn-management-and-size.csv\\noverall + 3 IUCN-management + 4 PA-size summed-gap shares\\nmatching-stratum bootstrap; two BH families\\n+ fig.pascm.pseudopanel.settlement.growth.twfe.\\nby-iucn-management-and-size.pdf\\nactive supplementary coefficient plot',
                  fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

  # ===== MANUSCRIPT =====
  subgraph cluster_manuscript {
    label='Manuscript'
    labeljust='l'
    style='dashed'
    color='#b7950b'
    fontname='Helvetica'
    fontsize=10
    fontcolor='#b7950b'

    m_supp [label='Protected areas slow settlement expansion worldwide\\nFigure 1: event-time path and summed effect\\nFigure 2: country and hotspot maps\\nFigure 3: ownership types and hotspots by biome\\nFigure 4: national moderator contrasts\\nFigure 5: pressure slopes\\nFigures S1-S16 and Tables S1-S9\\nonly pipeline-produced exhibits; routed below',
            fillcolor='#fcf3cf', penwidth=1.6]
  }

  # ===== EDGES =====
  raw_unmatch -> s_snap
  s_snap      -> a_unmatch

  a_unmatch -> s_padon [label='staged universe + manifest\\nthe donor surface: 97,357,510 eligible cells', fontsize=8,
                        fontcolor='#7f8c8d']
  raw_matchman -> s_padon [label='completed matching contract\\n+ input fingerprint',
                           fontsize=8, fontcolor='#7f8c8d']
  s_padon   -> a_padon

  a_padon   -> s_papress [label='exact focal pa_cells + producer manifest',
                          fontsize=8, fontcolor='#7f8c8d']
  raw_pop   -> s_papress [label='GHS-POP 2000 population + valid-data support',
                          fontsize=8, fontcolor='#7f8c8d']
  raw_built -> s_papress [label='built_2000 project-grid geometry only',
                          fontsize=8, fontcolor='#7f8c8d']
  s_papress -> a_papress

  a_padon   -> s_paurban [label='exact focal pa_cells + producer manifest',
                          fontsize=8, fontcolor='#7f8c8d']
  raw_smod  -> s_paurban [label='GHS-SMOD 2000 classes, read in place',
                          fontsize=8, fontcolor='#7f8c8d']
  s_paurban -> a_paurban

  # Stage 3c. The second edge out of a_unmatch into this sub-chain: papanel.R
  # re-reads the universe for the eight covariates and the centre attributes,
  # because the pool stores cell indices and no covariates at all. It re-applies
  # matching_keep_mask() from the config rather than trusting a stored row order,
  # and the two are tied together by the source MD5 -- the vintage gate.
  a_padon   -> s_papan [label='pool + producer manifest', fontsize=8,
                        fontcolor='#7f8c8d']
  a_unmatch -> s_papan [label='covariates + centre attributes\\nvalidated staged manifest, re-masked', fontsize=8,
                        fontcolor='#7f8c8d']
  raw_built -> s_papan [label='7 epochs at the\\nunion surface', fontsize=8,
                        fontcolor='#7f8c8d']
  raw_light -> s_papan [label='27 layers, warps\\nshared with s_light', fontsize=8,
                        fontcolor='#7f8c8d']
  s_papan   -> a_papan

  # NO STAGE 3d EDGES.

  # external.R fingerprints WSF in place; settlement.R requires that manifest
  # and validates the actual source before reading pixels.
  raw_wsf -> s_snap   [label='fingerprint in place\\n(never staged)', fontsize=8, fontcolor='#7f8c8d', style=dashed]
  raw_wsf -> s_settle [label='raw; reclassified and warped\\nin-script to data/tmp/', fontsize=8, fontcolor='#7f8c8d']
  s_snap  -> a_wsfman
  a_wsfman -> s_settle [label='required source fingerprint', fontsize=8,
                        fontcolor='#7f8c8d']
  raw_built -> s_settle [label='built_2000 land-mask fingerprint', fontsize=8,
                         fontcolor='#7f8c8d']

  s_settle -> a_setgrid
  a_setgrid -> s_papan [label='31 layers + collection manifest\\nsettlement at the DONOR surface\\nshare on [0,1] -> m2 on arrival',
                        fontsize=8, fontcolor='#7f8c8d']
  a_covar   -> s_papan [label='17 country columns + manifest\\nmerged on gid_0', fontsize=8,
                        fontcolor='#7f8c8d']

  # Nine edges, one per source file. The fan is the point: countryvars.R reads
  # each file separately and stops on a missing one.
  raw_cov_gdp  -> s_covar
  raw_cov_grow -> s_covar
  raw_cov_stab -> s_covar
  raw_cov_ppop -> s_covar
  raw_cov_rule -> s_covar
  raw_cov_scap -> s_covar
  raw_cov_agri -> s_covar
  raw_cov_libe -> s_covar
  raw_cov_add  -> s_covar

  s_covar -> a_covar

  # ===== STAGE 6 EDGES =====

  # The PA branch's first consumer. The label carries the sample definition
  # because it is NOT declared in the script: load_papanel_sample() in the config
  # owns it, which is the whole reason the PA branch cannot drift onto four
  # populations the way the pixel siblings did.
  a_papan -> s_pascm [label='light totals; full unit support first,\\nthen min_pa_cells=10 / min_donors=20',
                      fontsize=8, fontcolor='#7f8c8d']
  s_pascm     -> o_pascm_gap

  # The second consumer, on the other outcome. Same panel, same sample function,
  # same cuts -- the label differs only in the outcome argument, which is the
  # point: the two PA-level exhibits are separated by an outcome and not by a
  # sample definition.
  a_papan -> s_pascmb [label='built totals; full unit support first,\\nthen min_pa_cells=10 / min_donors=20',
                       fontsize=8, fontcolor='#7f8c8d']
  s_pascmb     -> o_pascmb_gap

  # Active two-outcome SI consumer. Both stored gap/diagnostic pairs supply the
  # fitted paths and fit diagnostics. The PA-panel edge supplies the centralized
  # baseline-development rule and one matching stratum per treated PA.
  o_pascm_gap  -> s_pascmcomp [label='annual lights gaps + diagnostics',
                               fontsize=8, fontcolor='#7f8c8d']
  o_pascmb_gap -> s_pascmcomp [label='built-up epoch gaps + diagnostics',
                               fontsize=8, fontcolor='#7f8c8d']
  a_papan      -> s_pascmcomp [label='2000 baseline + treated-PA stratum_id',
                               fontsize=8, fontcolor='#7f8c8d']
  s_pascmcomp  -> o_pascmcomp
  o_pascmcomp  -> m_supp [label='Figure S4\\nbuilt-up + lights',
                          fontsize=8, fontcolor='#7f8c8d']


  a_papan -> s_pascmg [label='arm=1 settlement > 0 in 2000 first;\\nthen full support + technical fit gates;\\ndifferenced within unit_id',
                       fontsize=8, fontcolor='#7f8c8d']
  s_pascmg     -> o_pascmg_gap
  s_pascmg     -> o_pascmg_plc
  s_pascmg     -> o_pascmg_wgt
  o_pascmg_gap -> s_pascmgsel [label='main-sample pre-fit screen + run_id',
                                fontsize=8, fontcolor='#7f8c8d']
  o_pascmg_wgt -> s_pascmgsel [label='ridge spatial weights',
                                fontsize=8, fontcolor='#7f8c8d']
  a_papan      -> s_pascmgsel [label='PA + pseudo-PA characteristics',
                                fontsize=8, fontcolor='#7f8c8d']
  a_unmatch    -> s_pascmgsel [label='ALL matching-eligible untreated cells\\nin the same 125 countries',
                                fontsize=8, fontcolor='#7f8c8d']
  a_setgrid    -> s_pascmgsel [label='common WSF support + settlement stocks\\n1985 / 1990 / 1995 / 2000',
                                fontsize=8, fontcolor='#7f8c8d']
  s_pascmgsel  -> o_pascmgsel
  o_pascmgsel  -> m_supp [label='Figure S1\\nsite selection',
                           fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pascmgfig [label='arm=1 gaps + post + stratum_id\\n+ embedded diagnostics',
                               fontsize=8, fontcolor='#7f8c8d']
  s_pascmgfig  -> o_pascmg

  # THE ONE EDGE THAT RUNS BACKWARDS, from a gap database into a data stage. The
  # pair panel needs BOTH: the gap for the counterfactual and the panel for the
  # PA arm it is subtracted from, plus every PA attribute and country field that
  # then rides on both arms. The sample cuts are retyped from the fitting script and asserted
  # against the label the gap database carries, so a drift halts rather than
  # silently pairing two populations.
  a_papan      -> s_dpascmg [label='settlement PA arm + 17 country fields,\\ndifferenced and validated',
                             fontsize=8, fontcolor='#7f8c8d']
  raw_wdpaown  -> s_dpascmg [label='SITE_ID -> own_type\\n8-category lookup + hash',
                             fontsize=8, fontcolor='#7f8c8d']
  o_pascmg_gap -> s_dpascmg [label='gap_ascm / gap_scm + the per-PA\\nPRE-TREATMENT MATCH STATISTICS',
                             fontsize=8, fontcolor='#7f8c8d']
  s_dpascmg    -> o_pascmgpair
  o_pascmgpair -> s_pascmgavoid [label='both arms + embedded pre-fit diagnostics',
                                 fontsize=8, fontcolor='#7f8c8d']
  s_pascmgavoid -> o_pascmgavoid
  o_pascmgavoid -> m_supp [label='abstract + Results\\ntotal + 95% CI',
                           fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pascmgcty [label='PA gap + counterfactual + stratum_id\\n+ main-figure pre-fit diagnostics',
                                fontsize=8, fontcolor='#7f8c8d']
  raw_countryvec -> s_pascmgcty [label='Figure 2 base map',
                                  fontsize=8, fontcolor='#7f8c8d']
  s_pascmgcty -> o_pascmgcty
  o_pascmgcty -> m_supp [label='Figure 2A\\ncountry map',
                          fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pascmghot [label='PA + synthetic arms, main-figure pre-fit diagnostics,\\nraw gaps, post indicator + matching strata',
                                fontsize=8, fontcolor='#7f8c8d']
  a_padon -> s_pascmghot [label='exact eligible pa_cells + producer manifest\\nPA identity / cell-count gate',
                           fontsize=8, fontcolor='#7f8c8d']
  raw_hotspots -> s_pascmghot [label='raster memberships + ordered polygon lookup',
                                fontsize=8, fontcolor='#7f8c8d']
  raw_countryvec -> s_pascmghot [label='Figure 4 base map only',
                                  fontsize=8, fontcolor='#7f8c8d']
  s_pascmghot -> o_pascmghot
  o_pascmghot -> m_supp [label='Figure 2B hotspot map\\nFigure S8 single hotspots\\nTable S4 groups',
                          fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pascmgtwfe [label='the ONLY artifact it reads',
                                fontsize=8, fontcolor='#7f8c8d']
  s_pascmgtwfe -> o_pascmgtwfe
  o_pascmgtwfe -> m_supp [label='Table S2\\nregression table',
                           fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pascmgint [label='PA gap + counterfactual +\\ndiagnostics + 17 country fields',
                               fontsize=8, fontcolor='#7f8c8d']
  s_pascmgint -> o_pascmgint
  o_pascmgint -> m_supp [label='Figure 4 High-Low differences\\nFigure S12 Low and High effects',
                          fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pascmgown [label='PA gap + counterfactual + own_type\\n+ stratum_id + pre-fit diagnostics',
                               fontsize=8, fontcolor='#7f8c8d']
  s_pascmgown -> o_pascmgown
  o_pascmgown -> s_pascmgownhot [label='7 ownership rows', fontsize=8, fontcolor='#7f8c8d']
  o_pascmghot -> s_pascmgownhot [label='by-hotspot.groups.csv:\\n5 ecosystem groups + outside hotspots',
                                 fontsize=8, fontcolor='#7f8c8d']
  s_pascmgownhot -> o_pascmgownhot
  o_pascmgownhot -> m_supp [label='Figure 3', fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pascmgaccess [label='treated arm + access + pre-fit diagnostics',
                                  fontsize=8, fontcolor='#7f8c8d']
  s_pascmgaccess -> o_pascmgaccess
  a_papress -> s_pascmgpress [label='50-km PA-level baseline population',
                              fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pascmgpress [label='treated-arm gaps + event time + pre-fit diagnostics',
                                 fontsize=8, fontcolor='#7f8c8d']
  s_pascmgpress -> o_pascmgpress
  o_pascmgpair -> s_pascmgtypes [label='PA + synthetic arms, PA attributes,\\nstrata + pre-fit diagnostics',
                                 fontsize=8, fontcolor='#7f8c8d']
  a_palight [label='paurban.data.pa.light.pressure.fst + .manifest.Rds\\none 50-km ring per focal PA: mean DN 2000 + support',
             fillcolor='#d4e6f1', style='filled,rounded']
  o_palightan [label='…settlement.growth.light.pressure.csv\\n+ fig.pascm.pseudopanel.settlement.growth.light.pressure.pdf',
               fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_pacon [label='…settlement.growth.contrasts.csv\\n+ direct contrasts, SEs and adjusted p-values table',
           fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_panvl [label='…settlement.growth.national-vs-local.csv + replication table fragment',
           fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_paprefit [label='…settlement.growth.prefit{,.dependence}.csv + table fragment',
              fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_padesc [label='…settlement.growth.{sample-flow,descriptives,trajectories,support}.csv\\n+ sample-flow, descriptives and support table fragments\\n+ fig.papanel.scm.settlement.growth.trajectories.pdf',
            fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_pasamp [label='…settlement.growth.samples.csv + analysis sample table\\n+ moderator sample fragment for replication',
            fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  a_padon -> s_palight [label='exact focal pa_cells + producer manifest', fontsize=8, fontcolor='#7f8c8d']
  raw_light -> s_palight [label='harmonized lights 2000, via ensure_on_grid()', fontsize=8, fontcolor='#7f8c8d']
  s_palight -> a_palight
  a_palight -> s_palightan
  o_pascmgpair -> s_palightan
  s_palightan -> o_palightan
  o_paurbanan [label='…settlement.growth.urban.proximity.csv\\n+ fig.pascm.pseudopanel.settlement.growth.urban.proximity.pdf',
               fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  a_paurban -> s_paurbanan [label='PA-mean distance to the nearest urban centre', fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_paurbanan
  o_pascmgavoid -> s_paurbanan [label='headline share, as a gate', fontsize=8, fontcolor='#7f8c8d']
  s_paurbanan -> o_paurbanan
  s_accessproxfig [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\naccess-proximity.fig.R\\nquintile effects and travel-time contrast',
                   fillcolor='#d5e8d4', style='filled,rounded']
  o_accessproxfig [label='fig.pascm.pseudopanel.settlement.growth.access-proximity.pdf\\ntravel time and distance: quintile effects and intervals\\n+ travel-time contrast; ranges and PA counts below',
                   fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_pascmgaccess -> s_accessproxfig [label='five quintiles', fontsize=8]
  o_panvl -> s_accessproxfig [label='travel-time Q1 minus Q5', fontsize=8]
  o_paurbanan -> s_accessproxfig [label='five distance quintiles', fontsize=8]
  s_accessproxfig -> o_accessproxfig
  o_accessproxfig -> m_supp [label='Figure S5', fontsize=8, fontcolor='#7f8c8d']
  o_paslope [label='…settlement.growth.pressure.slopes.csv\\n+ fig.pascm.pseudopanel.settlement.growth.pressure.slopes.pdf\\nmain-text Figure 6',
             fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_pascmgpair -> s_paslope [label='PA gap + counterfactual + access', fontsize=8, fontcolor='#7f8c8d']
  a_papress -> s_paslope
  a_palight -> s_paslope
  s_paslope -> o_paslope
  o_paslope -> m_supp [label='Figure 5', fontsize=8, fontcolor='#7f8c8d']
  s_pressurequint [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\npressure-quintiles.fig.R\\ncountry-bootstrap intervals from both quintile ledgers',
                   fillcolor='#d5e8d4', style='filled,rounded']
  o_pressurequint [label='fig.pascm.pseudopanel.settlement.growth.pressure-quintiles.pdf\\npopulation density and lights: quintile effects and intervals\\n+ Q5 minus Q1 contrasts; ranges and PA counts below',
                   fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_pascmgpress -> s_pressurequint [label='50-km percentage quintiles', fontsize=8]
  o_palightan -> s_pressurequint [label='50-km percentage quintiles', fontsize=8]
  s_pressurequint -> o_pressurequint
  o_pressurequint -> m_supp [label='Figure S6', fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pacon
  s_pacon -> o_pacon
  o_pacon -> m_supp [label='Table S8: subgroup contrasts', fontsize=8, fontcolor='#7f8c8d']
  o_pascmgint -> s_panvl
  o_pascmgpress -> s_panvl
  o_palightan -> s_panvl
  o_pascmgpair -> s_panvl [label='accessibility contrast', fontsize=8, fontcolor='#7f8c8d']
  s_panvl -> o_panvl
  o_pascmgaccess -> s_panvl [label='quintile shares and SEs to reproduce', fontsize=8, fontcolor='#7f8c8d']
  a_papan -> s_padesc [label='registry + settlement stocks', fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_padesc [label='fitted set, screen,\\ntwo-arm growth paths', fontsize=8, fontcolor='#7f8c8d']
  o_pascmg_wgt -> s_padesc [label='stored weights', fontsize=8, fontcolor='#7f8c8d']
  s_padesc -> o_padesc
  o_pascmgpair -> s_paprefit
  s_paprefit -> o_paprefit
  o_paprefit -> m_supp [label='Table S5A: pre-designation fit', fontsize=8, fontcolor='#7f8c8d']
  o_padesc -> m_supp [label='Table S1 and Figure S9\\nsample flow, descriptives, trajectories', fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pasamp [label='main-sample gate', fontsize=8, fontcolor='#7f8c8d']
  o_pascmgavoid -> s_pasamp
  o_pascmgint -> s_pasamp
  o_pasplit -> s_pasamp
  o_pascmgown -> s_pasamp
  o_pascmgtypes -> s_pasamp
  o_pascmghot -> s_pasamp
  o_pascmgcty -> s_pasamp
  o_pacoh -> s_pasamp
  o_pascmgaccess -> s_pasamp
  o_pascmgpress -> s_pasamp
  o_palightan -> s_pasamp
  o_paurbanan -> s_pasamp
  s_pasamp -> o_pasamp
  o_pasamp -> m_supp [label='Table S3: samples per analysis', fontsize=8, fontcolor='#7f8c8d']

  o_paperm [label='…settlement.growth.moderators.permutation.csv\\n+ replication table\\n+ fig.…moderators.permutation.pdf',
            fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_pasplit [label='…settlement.growth.moderators.{diagnostics,splits,distributions}.csv\\n+ diagnostics and cutoffs table fragments\\n+ distributions, terciles and bins figures',
             fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_pascmgpair -> s_paperm
  o_pascmgint -> s_paperm [style=dashed, label='contrasts to reproduce', fontsize=8, fontcolor='#7f8c8d']
  s_paperm -> o_paperm
  o_paperm -> m_supp [label='Figure S14: permutation', fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pasplit
  x_polity -> s_pasplit
  x_polity -> s_pascmgint
  x_polity -> s_paperm
  s_pasplit -> o_pasplit
  o_pasplit -> m_supp [label='Figures S13, S15, S16\\nTable S9', fontsize=8, fontcolor='#7f8c8d']

  o_pacoh [label='…settlement.growth.by-cohort.csv + .by-event-time.csv\\n+ two pub/tables fragments',
           fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_pabase [label='…scm.settlement.growth.donors.baseline.csv\\n+ pub/tables/tab.papanel.scm.settlement.growth.donors.baseline.tex',
            fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_paplc [label='…settlement.growth.placebo.csv + .placebo.draws.csv\\n+ fig.pascm.pseudopanel.settlement.growth.placebo.pdf',
           fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_pascmgpair -> s_pacoh
  s_pacoh -> o_pacoh
  o_pacoh -> m_supp [label='Table S6 cohorts\\nFigure S3 event-time data', fontsize=8, fontcolor='#7f8c8d']
  a_papan -> s_pabase
  o_pascmgpair -> s_pabase [label='main-sample screen', fontsize=8, fontcolor='#7f8c8d']
  o_pascmg_wgt -> s_pabase [label='stored weights', fontsize=8, fontcolor='#7f8c8d']
  s_pabase -> o_pabase
  o_pabase -> m_supp [label='Figure S9 table: donor baseline', fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_paplc
  o_pascmg_plc -> s_paplc [label='stored donor placebos', fontsize=8, fontcolor='#7f8c8d']
  s_paplc -> o_paplc
  o_paplc -> m_supp [label='Figure S11: pooled placebo', fontsize=8, fontcolor='#7f8c8d']

  s_figsupport [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\nfigure-support.R\\nevent-time, moderator and placebo support',
                   fillcolor='#d5e8d4', style='filled,rounded']
  o_figsupport [label='pub/tables/tab.pascm.pseudopanel.settlement.growth.\\nfigure-support.{event-time,moderators,permutation,placebo}.tex',
                   fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_pascmg -> s_figsupport
  o_padesc -> s_figsupport
  o_pascmgint -> s_figsupport
  o_pasamp -> s_figsupport
  o_pasplit -> s_figsupport
  o_paperm -> s_figsupport
  o_paplc -> s_figsupport
  s_figsupport -> o_figsupport
  o_figsupport -> m_supp [label='tables beneath Figures S3, S11, S12, S14', fontsize=8, fontcolor='#7f8c8d']

  s_appgroups [label='paurban.analysis.pascm.pseudopanel.settlement.growth.\\nappendix-groups.R\\noutcome coverage and subgroup support',
                   fillcolor='#d5e8d4', style='filled,rounded']
  o_appgroups [label='pub/tables/tab.appendix-groups.\\n{complementary,management-size,hotspots,\\nterciles,political-quintiles}.tex',
                   fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_pascmcomp -> s_appgroups
  o_pascmgtypes -> s_appgroups
  o_pascmghot -> s_appgroups
  o_pasplit -> s_appgroups
  s_appgroups -> o_appgroups
  o_appgroups -> m_supp [label='tables beneath Figures S4, S7, S8, S15, S16', fontsize=8, fontcolor='#7f8c8d']

  o_pasdid [label='paurban.analysis.papanel.sdid.settlement.growth{,.event}.csv + .gaps.fst\\nSC / augmented SC / synthetic DiD per PA: totals, pre-fit, event path',
            fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_papool [label='paurban.analysis.papanel.pooled.settlement.growth{,.event}.csv\\npooled estimators: totals, bootstrap se, pre-fit, event path',
            fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_paest [label='paurban.analysis.papanel.estimators.settlement.growth.csv\\n+ pub/tables/tab.papanel.estimators.settlement.growth.tex\\n+ fig.papanel.estimators.settlement.growth.pdf',
           fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']
  o_pa2012 [label='paurban.analysis.papanel.scm.settlement.growth.to2012.csv\\n+ pub/tables/tab.papanel.scm.settlement.growth.to2012.tex\\nall years vs without 2013-2015, with sample and follow-up counts',
            fillcolor='#d4e6f1', color='#d35400', style='filled,rounded']

  a_papan -> s_pasdid
  o_pascmg_gap -> s_pasdid [label='augmented-SC gaps + screen', fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pasdid [label='treated outcome check', fontsize=8, fontcolor='#7f8c8d']
  s_pasdid -> o_pasdid
  a_papan -> s_papool
  o_pascmg_gap -> s_papool
  o_pascmgpair -> s_papool [label='PA attributes + screen', fontsize=8, fontcolor='#7f8c8d']
  s_papool -> o_papool
  o_pasdid -> s_paest
  o_papool -> s_paest
  o_pascmgavoid -> s_paest [label='headline total', fontsize=8, fontcolor='#7f8c8d']
  s_paest -> o_paest
  o_paest -> m_supp [label='Figure S10 and Table S7\\nalternative estimators', fontsize=8, fontcolor='#7f8c8d']
  a_papan -> s_pa2012
  o_pascmgpair -> s_pa2012 [label='stored gaps to reproduce', fontsize=8, fontcolor='#7f8c8d']
  s_pa2012 -> o_pa2012
  o_pa2012 -> m_supp [label='Table S5B: record through 2012', fontsize=8, fontcolor='#7f8c8d']

  s_pascmgtypes -> o_pascmgtypes
  o_pascmgtypes -> m_supp [label='Figure S7\\nmanagement and size',
                           fontsize=8, fontcolor='#7f8c8d']


  # THE DONOR-GEOMETRY METHODS EXHIBIT. It
  # needs the panel (to refit and recover w), the pseudopanel (to prove the
  # refit reproduces the published fit) and padonors.rds (for the cell geometry
  # that no results/ artifact carries). The pair-panel edge is the GATE, not an input
  # to the drawing, which is why it is labelled as such.
  a_papan      -> s_pascmgdon
  a_padon      -> s_pascmgdon [label='pa_cells / pool_cells —\\nTHE GEOMETRY',
                               fontsize=8, fontcolor='#7f8c8d']
  o_pascmgpair -> s_pascmgdon [label='THE GATE: reproduce arm=1 gaps\\n+ embedded weight summaries',
                                fontsize=8, fontcolor='#7f8c8d']
  s_pascmgdon  -> o_pascmgdon
  o_pascmgdon  -> m_supp [label='Figure S2\\ndonor pool',
                           fontsize=8, fontcolor='#7f8c8d']

  # Manuscript exhibit edges. Only outputs actively loaded or numerically quoted
  # in paurban_06 reach this node.
  o_pascmg -> m_supp [label='Figure 1\\nFigure S3',
                       fontsize=8, fontcolor='#7f8c8d']

  # ===== DATA DEPOSIT =====
  # The public data record carries the two panels without the WDPA attributes.
  # A reader restores them from a WDPA download; the result equals a_papan and
  # o_pascmgpair.
  x_deposit [label='Zenodo data record\\nPA panel and pair panel WITHOUT WDPA attributes\\n+ fit outputs + PA-level pressure files\\n+ reference checksums',
             fillcolor='#eaeded']
  raw_wdpa  [label='WDPA public release, February 2026\\ngeodatabase supplied by the reader\\n(not redistributed)',
             fillcolor='#fdf2e9']
  s_restore [label='paurban.data.deposit.restore.R\\nrebuilds IUCN class, ownership, GIS area, size class\\nwith the filters and classes of the sister project\\nverifies against the deposited checksums',
             fillcolor='#fadbd8']
  o_restore [label='PA panel and pair panel\\nwith the four WDPA attributes restored\\n(equal to the panels the analysis ran on)',
             fillcolor='#d4e6f1']
  x_deposit -> s_restore
  raw_wdpa  -> s_restore
  s_restore -> o_restore

  # Notes anchored without disturbing the flow

}
"


g <- grViz(dot)

# Render. PDF only (vector) -- keeps the dense node labels legible at any zoom.
svg_text <- export_svg(g)

out_pdf <- file.path(".", "paurban.pipeline.pdf")

rsvg_pdf(charToRaw(svg_text), file = out_pdf)

cat("Saved to", out_pdf, "\n")
