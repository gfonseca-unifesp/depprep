# depprep 0.1.0

## Figures of the app in code

* New `plot_classes()`, `plot_correlation_change()` and `save_figure()`: the class
  preview of step 5 of the app, each correlation raw against corrected, and the function
  with which the app saves every figure. A figure drawn in code is the file the app
  downloads.
* `run_app()`, step 5: a new figure of each correlation raw against corrected, with the
  other mode of step 4 when it ran and the pairs where the two modes differ most.

## Default of R in space-time (stage 9, decision D29)

* `correct()` gains the mode `"conditional_ar"`, for space-time data: the residuals of the
  conditional mode, pair by pair, then an AR filter of each site with the coefficients of
  each group. It is the new default of `R` in space-time, in the package and in the app;
  `mode = "whiten"` gives the previous default. The data matrix `X` does not change.
* `diagnose_variables()` warns when `nsim` is too low for space-time data, where the
  spatial p-value is the smallest of 6 time slices times 6: below 120 permutations no
  variable can show spatial dependence.
* `run_app()` compares two modes of `R` by default in step 4, lists the pairs that differ by
  0.2 or more, and shows the expected time in steps 4 and 5.
* `run_app()`, step 3: the diagnosis is shown in sections that open and close; the regime
  of a variable is changed in the table itself; the table says what each group's basis is
  built from; the variogram shows the model the diagnosis fitted; the basis of a group can
  be compared with the default (a map or series of the large-scale part each removes); and
  a guide says what the diagnosis means for the correction. The maps fill their width.
* `run_app()`: the number of classes of k-means and SOM is set in step 2; step 5 shows the
  Moran correlograms before and after and the matrix of Delta R, drawn as in the report;
  step 6 shows the report before it is downloaded.
* The parallel processes of `correct(cores = )` start without the `.Rprofile` of the working
  directory and with the libraries of the session, so several processes work in the app
  opened with `shiny::runGitHub()`.

## Simulation (stage 9, protocol-v1.3.1)

* `sim_spatiotemporal()` gains `residual_range`, `residual_phi` and `noise_share`: the
  association between the residual components can be autocorrelated in space and time,
  and each variable can have noise of its own. With the defaults every output is the
  same as before.

## Missing values (stage 9, decision D26)

* Missing values (`NA`) in the data are accepted, without imputation: each variable
  uses its observed rows. `diagnose_variables()` computes each signature on the
  observed sites or times (gaps stay in place in a series); `build_group_basis()`
  selects the terms with a missing value counting as the variable's mean; `correct()`
  regresses each variable on its basis over its observed rows (in the whitening mode,
  each time is whitened at its observed sites and the AR filter skips the gaps) and
  computes `R` pairwise; `variation_partition()` and `verify()` describe each variable
  on its observed rows; the app accepts empty cells. The scale mode still needs
  complete data. With complete data every output is the same as before.

## Drivers (stage 9)

* `correct(covariates = )` conditions on drivers that vary in time only (decision D15),
  one row per time step with the lags as columns: they are added to the basis of every
  group (and are the basis of the variables without dependence), so the correction
  also removes what they explain. The output then has the variation partition of each
  variable (`partition`). Without covariates every output is the same as before.
* `variation_partition()` splits the variance of each variable into the parts explained
  by its position only, by the drivers only, by both, and the residual, with adjusted
  R-squared (Peres-Neto et al. 2006).

## Package, menu and interface (stage 8)

* `basis_menu()` with `term_trend()`, `term_cycle()`, `term_mem()` and `term_aem()`:
  the user chooses the structures a basis is built from, and `build_group_basis()` and
  `correct()` search the parameters within the menu. Without a menu the
  bases are the same as before.
* `verify()` gives the local Moran's I of the corrected variables (`lisa`), to see
  where structure is left, and the same descriptions of the raw data before the
  correction (`correlograms_before`, `lisa_before`, and the Ljung-Box test in time).
* `diagnosis_table()` gathers what the diagnosis found for each variable (signature,
  regime, group, stability) in one table to read or save.
* `report_correction()` writes one self-contained HTML page that explains a correction,
  opening with the diagnosis and showing every test before and after.
* `run_app()` opens a point-and-click interface to the whole workflow, with longitude
  and latitude as coordinates. The diagnosis shows each variable's variogram, Moran
  correlogram and map, or its series with the linear and cubic trends, ACF and
  periodogram; the menu of structures explains each term and draws the neighbourhood
  graph and the direction of the directional maps. The diagnosis and the local Moran's
  I can be downloaded.
* `term_aem(direction)` takes the direction counter-clockwise from the x axis, as
  documented; it was taken as a compass bearing before.
* Example tables of the Foz do Amazonas ocean case in `inst/extdata/`.
* The diagnosis, the bases and the correction stop with a clear message on missing
  values instead of filling them.
* The Q3 warning of `verify()` uses one threshold per data family (amendment
  protocol-v1.2 of the simulation study).

## Method and simulation study (stages 0 to 7)

* Simulation generators with known truth (`sim_spatial()`, `sim_temporal()`,
  `sim_spatiotemporal()`).
* The diagnosis of each variable (`diagnose_variables()`, `classify_regime()`), the
  grouping by regime (`group_regimes()`) and the shared bases (`build_group_basis()`,
  `union_basis()`).
* The correction (`correct()`, with the conditional, whitening and scale modes) and its
  verification (`verify()`), with the defaults chosen in the simulation studies.
