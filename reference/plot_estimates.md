# Plot estimated model quantities

Generate a ggplot2 object plotting estimated quantities over time,
optionally compared to the simulated values.

## Usage

``` r
plot_estimates(
  hiv_list,
  quantity,
  start_year = 0,
  chain_results = FALSE,
  hiv_list_2 = NULL,
  model_1_name = "Model 1",
  model_2_name = "Model 2",
  credible_intervals = TRUE,
  sim_comparison = c("sampled", "generative"),
  colours = NULL
)
```

## Arguments

- hiv_list:

  A list returned from the `postproc` function containing model
  estimates, or a named list of model results. Names are used as plot
  labels.

- quantity:

  A string specifying the quantity to plot. Options are "incidence",
  "incidence_cob", "undiag_prev", "undiag_migration", "all_migration",
  "diag_prob", "diagnoses", "migration_prob", "transfers",
  "transfers_detected", "ratio_abroad_uk", "detect_prob",
  "migrant_hiv_prevalence", "alpha_diag_mig" (the scalar born-abroad
  diagnosis offset), and "abroad_age_disc" (the age-composition
  discrepancy of undiagnosed arrivals, with any simulated truth).

- start_year:

  An integer offset added to the stored estimate years for the x-axis
  (default is 0). Leave this at 0 when estimates already contain
  calendar years.

- chain_results:

  A logical indicating whether to plot chain-by-chain estimates (default
  is FALSE).

- hiv_list_2:

  An optional second list of model estimates for comparison (default is
  NULL).

- model_1_name:

  A string specifying the name of the first model for the legend
  (default is "Model 1").

- model_2_name:

  A string specifying the name of the second model for the legend
  (default is "Model 2").

- credible_intervals:

  A logical indicating whether to plot 95% credible intervals (default
  is TRUE).

- sim_comparison:

  A string specifying which simulated values to compare against when
  `hiv_list` contains simulated data. Options are `"sampled"` (the
  stochastic realisation for the particular seed, the default) or
  `"generative"` (deterministic expected values).

- colours:

  Optional character vector of model or chain colours. Unnamed values
  are matched in legend order; named values must match legend labels.

## Value

A ggplot2 object.

## Examples

``` r
# See ?run_backcalc for a full end-to-end workflow.
invisible(NULL)
```
