# compQG

Quantitative genetics of compositional traits (proportions that sum to one):
multivariate animal models on the isometric log-ratio scale, fitted with
MCMCglmm, with summaries that do not depend on the choice of ilr basis.

`compQG` is a placeholder name. This is a first draft of the package skeleton.

## Install (development version)

```r
# install.packages("devtools")
devtools::install("path/to/compQG")
```

## Example

```r
library(compQG)

set.seed(1)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 300, n_sires = 30)
truth <- comp_params(c(neut = 0.5, lymph = 0.3, mono = 0.15, eos = 0.05))
dat <- simulate_comp(ped, truth)

fit <- fit_comp_animal(dat, parts = c("neut", "lymph", "mono", "eos"),
                       pedigree = ped)
summary(fit)
```

## Developing

Open the folder in RStudio, then use `devtools::load_all()`,
`devtools::document()`, `devtools::test()` and `devtools::check()`.
See `dev/setup_history.R` for how the skeleton was put together.
