# bulkRNAseq-main-pca-variance-attribution

Attributes each principal component to the factors of the design table, in the two readings the
reference reports use:

- **Independent** - every factor in one model per component, each factor's p-value from an F test on
  dropping it. The variance a factor explains that nothing else in the design could explain.
- **Dependent-tolerant** - each factor fitted on its own, so factors confounded with one another both
  register instead of cancelling out.

A factor strong in the dependent panel and absent from the independent one is confounded with another
factor of the design. That contrast is the point of showing both.

`scripts/pca_variance_attribution.R` provides `pca_variance_attribution()` (returns the per-component,
per-factor table) and `plot_variance_attribution()` (the tile plot, styled by the project
`figure_style.R`). See `SKILL.md` for which design columns feed which view.
