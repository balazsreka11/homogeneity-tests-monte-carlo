# Homogeneity Tests – Monte Carlo Power Study

Monte Carlo comparison of statistical homogeneity tests (Chi-squared, Kolmogorov–Smirnov, Kruskal–Wallis, Cramér–von Mises, Anderson–Darling, Kuiper, Wasserstein, energy) across 23 distributions and sample sizes from 10 to 1000, with an interactive Shiny app.

TDK project, Corvinus University of Budapest.

## Files

- `simulations_parallel.R`: runs the simulation and writes `simulation_results_summary.csv`
- `diagrams_v2_shiny.R`: makes the plots and regressions, then starts the Shiny app
- `distributions.xlsx`: characteristics of the distribution pairs

## License

MIT
