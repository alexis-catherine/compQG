# Compositional data

This article explains the ideas `compQG` is built on, using nothing but
small calculations: no model is fitted, so every chunk runs in a
fraction of a second. If you only want to fit a model, start with
[`vignette("compQG")`](https://alexisgarretson.com/compQG/articles/compQG.md)
and come back here when the output raises a question.

``` r

library(compQG)
```

## 1. What makes a trait compositional

A trait is compositional when it is made of parts of a whole and only
the relative sizes of the parts carry information. White blood cell
differentials, milk composition (fat, protein, lactose, water),
microbiome relative abundances, diet fractions and time budgets are all
examples. Whether they arrive as proportions, percentages or counts, the
total is either fixed by design (100%, 24 hours) or uninformative (how
many cells happened to be counted, how deep a sample was sequenced).

Because the total is fixed, the parts are not free to vary on their own.
That single fact, the unit-sum constraint or closure, is behind every
problem below.

## 2. Correlations from closure

Take four parts whose absolute amounts vary independently: no part
affects any other. Then express each individual’s amounts as shares of
its total, which is all we would see in a blood smear or a sequencing
run.

``` r

set.seed(1)
n <- 5000
amounts <- cbind(neut = rlnorm(n, log(50), 0.4),
                 lymph = rlnorm(n, log(30), 0.4),
                 mono = rlnorm(n, log(15), 0.4),
                 eos = rlnorm(n, log(5), 0.4))
props <- amounts / rowSums(amounts)

round(cor(amounts), 2)   # amounts: independent
#>        neut lymph mono   eos
#> neut   1.00 -0.01 0.03  0.00
#> lymph -0.01  1.00 0.00 -0.02
#> mono   0.03  0.00 1.00  0.01
#> eos    0.00 -0.02 0.01  1.00
round(cor(props), 2)     # proportions: forced correlations
#>        neut lymph  mono   eos
#> neut   1.00 -0.80 -0.44 -0.27
#> lymph -0.80  1.00 -0.13 -0.01
#> mono  -0.44 -0.13  1.00  0.12
#> eos   -0.27 -0.01  0.12  1.00
```

The proportions are correlated, mostly negatively, even though the
amounts are independent. Neutrophils make up half of the total, so when
they go up every other share must go down. These correlations come from
the arithmetic of closure, not from biology. The same thing happens to
*genetic* correlations: a genetic correlation between two proportions
mixes any real shared genetics with the constraint (Section 6).

### Subcompositional incoherence

A second symptom: correlations between proportions depend on which other
parts were measured. Drop eosinophils and re-close the remaining three
parts:

``` r

sub <- props[, c("neut", "lymph", "mono")]
sub <- sub / rowSums(sub)
round(c(four_parts = cor(props[, "lymph"], props[, "mono"]),
        three_parts = cor(sub[, "lymph"], sub[, "mono"])), 3)
#>  four_parts three_parts 
#>      -0.130      -0.115
```

The correlation between lymphocytes and monocytes changed, though
nothing about those two cell types did. A method whose answer about two
parts depends on which *other* parts were measured is called
subcompositionally incoherent. Studies that count different subsets of
cell types, or that use different reference databases for a microbiome,
cannot be compared on that scale.

## 3. Log-ratios

The ratio of two parts does not depend on the total, so it is the same
whether you look at amounts, proportions, percentages or a
subcomposition:

``` r

i <- 1:3
cbind(amounts = amounts[i, "lymph"] / amounts[i, "mono"],
      proportions = props[i, "lymph"] / props[i, "mono"],
      subcomposition = sub[i, "lymph"] / sub[i, "mono"])
#>       amounts proportions subcomposition
#> [1,] 1.504304    1.504304       1.504304
#> [2,] 3.925187    3.925187       3.925187
#> [3,] 1.546552    1.546552       1.546552
```

Working with logarithms of ratios, log-ratios, gives traits that can be
any real number and that behave well under addition. Aitchison (1986)
built a full statistical theory of compositions on log-ratios, and that
is the scale `compQG` fits its model on.

A log-ratio such as log(neut / lymph) is an ordinary quantitative trait.
It has a heritability and genetic correlations with other traits, and
none of them is distorted by closure.

## 4. From parts to coordinates: the ilr transform

With D parts there are many log-ratios (D(D - 1) / 2 pairwise ones, plus
ratios of groups), but only D - 1 of them are free: once you know D - 1
suitably chosen log-ratios, all the others follow. A multivariate model
needs exactly D - 1 traits that capture all the information without
redundancy.

The isometric log-ratio (ilr) transform (Egozcue et al. 2003) gives such
a set. Each ilr coordinate is a scaled log-ratio between the geometric
means of two groups of parts. The coordinates are orthonormal, which
means distances and variances behave as in ordinary Euclidean space.
[`comp_ilr()`](https://alexisgarretson.com/compQG/reference/comp_ilr.md)
computes them:

``` r

Z <- comp_ilr(props[1:3, ])
Z
#>            z1        z2        z3
#> [1,] 1.235381 0.6854914 0.6098395
#> [2,] 1.285008 1.4098933 0.5081915
#> [3,] 1.237233 0.7113096 0.6153877
#> attr(,"basis")
#>               z1         z2         z3
#> neut   0.8660254  0.0000000  0.0000000
#> lymph -0.2886751  0.8164966  0.0000000
#> mono  -0.2886751 -0.4082483  0.7071068
#> eos   -0.2886751 -0.4082483 -0.7071068
#> attr(,"basis")attr(,"contrasts")
#> [1] "neut / lymph+mono+eos" "lymph / mono+eos"      "mono / eos"
attr(attr(Z, "basis"), "contrasts")
#> [1] "neut / lymph+mono+eos" "lymph / mono+eos"      "mono / eos"
```

Four parts give three coordinates, `z1`, `z2` and `z3`. The labels say
what each one contrasts: `z1` is neutrophils against the geometric mean
of the other three. These are the “traits” you see in `summary(fit)`,
which reports MCMCglmm’s own output on the coordinate scale.

The transform is fully reversible, so no information is lost:

``` r

round(comp_ilr_inv(Z), 4)
#>        neut  lymph   mono    eos
#> [1,] 0.5502 0.2312 0.1537 0.0649
#> [2,] 0.5028 0.3605 0.0919 0.0448
#> [3,] 0.5491 0.2352 0.1521 0.0637
round(props[1:3, ], 4)
#>        neut  lymph   mono    eos
#> [1,] 0.5502 0.2312 0.1537 0.0649
#> [2,] 0.5028 0.3605 0.0919 0.0448
#> [3,] 0.5491 0.2352 0.1521 0.0637
```

### The basis

The matrix that defines the coordinates is the basis: a D x (D - 1)
matrix whose columns are orthonormal and each sum to zero. The default
in `compQG` is the pivot basis of Hron et al., in which coordinate j
contrasts part j with every part after it:

``` r

Psi <- comp_ilr_basis(4, parts = colnames(props))
round(Psi, 3)
#>           z1     z2     z3
#> neut   0.866  0.000  0.000
#> lymph -0.289  0.816  0.000
#> mono  -0.289 -0.408  0.707
#> eos   -0.289 -0.408 -0.707
#> attr(,"contrasts")
#> [1] "neut / lymph+mono+eos" "lymph / mono+eos"      "mono / eos"
round(crossprod(Psi), 10)   # identity: orthonormal columns
#>    z1 z2 z3
#> z1  1  0  0
#> z2  0  1  0
#> z3  0  0  1
colSums(Psi)                # zero: each column is a contrast
#>            z1            z2            z3 
#> -1.665335e-16 -1.110223e-16  1.110223e-16
```

There are infinitely many valid bases, and each is a rotation of the
others.
[`vignette("custom-bases")`](https://alexisgarretson.com/compQG/articles/custom-bases.md)
shows how to build one whose coordinates are contrasts you care about.

## 5. Basis-free results

A model fitted to ilr coordinates estimates a (D - 1) x (D - 1) genetic
covariance matrix G and residual matrix R. Their entries depend on the
basis: the heritability of `z1` in one basis is the heritability of a
different log-contrast from `z1` in another basis.

But any log-ratio can be written as a weight vector w on the clr scale
(for log(a / b), +1 on a and -1 on b), and its genetic variance is w’
Psi G Psi’ w. If you rotate the basis by an orthogonal matrix Q, the
fitted G becomes Q’ G Q and Psi becomes Psi Q, so Psi G Psi’ is
unchanged. Every log-ratio therefore has the same heritability whatever
basis was used. Check it with the true parameters of a simulation:

``` r

tp <- comp_params(c(neut = 0.5, lymph = 0.3, mono = 0.15, eos = 0.05),
                  h2 = 0.3)

# A random rotation, giving a second, equally valid basis.
Q <- qr.Q(qr(matrix(rnorm(9), 3)))
Psi2 <- tp$basis %*% Q

h2_logratio <- function(basis, VA, VR, a, b) {
  w <- setNames(numeric(nrow(basis)), rownames(basis))
  w[a] <- 1; w[b] <- -1
  va <- drop(t(w) %*% basis %*% VA %*% t(basis) %*% w)
  vr <- drop(t(w) %*% basis %*% VR %*% t(basis) %*% w)
  va / (va + vr)
}

# The same genetic model, expressed in the second basis.
VA2 <- t(Q) %*% tp$VA %*% Q
VR2 <- t(Q) %*% tp$VR %*% Q

c(pivot_basis = h2_logratio(tp$basis, tp$VA, tp$VR, "neut", "lymph"),
  rotated_basis = h2_logratio(Psi2, VA2, VR2, "neut", "lymph"))
#>   pivot_basis rotated_basis 
#>        0.3875        0.3875

# Heritabilities of the coordinates themselves do change:
round(rbind(pivot = diag(tp$VA) / diag(tp$VA + tp$VR),
            rotated = diag(VA2) / diag(VA2 + VR2)), 3)
#>            z1    z2    z3
#> pivot   0.354 0.281 0.194
#> rotated 0.239 0.382 0.208
```

This is why
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
reports log-ratio heritabilities, the range of heritabilities across all
log-contrasts (`h2_min`, `h2_max`), the leading genetic direction
(`gmax`) and proportion-scale summaries, all of which are basis-free,
and leaves coordinate heritabilities out unless you ask for them.

## 6. Two scales: log-ratios and proportions

Log-ratios are the natural scale for the model, but many questions are
about the proportions themselves, such as the heritability of the
neutrophil percentage. `compQG` reports both.

The proportion scale is reached by pushing the genetic and residual
distributions through the inverse ilr transform.
[`comp_to_proportion()`](https://alexisgarretson.com/compQG/reference/comp_to_proportion.md)
does that for any set of ilr-scale parameters. The default `"exact"`
method uses Monte Carlo integration; `"delta"` uses a first-order
approximation:

``` r

set.seed(2)
ps <- comp_to_proportion(tp$mu, tp$VA, tp$VR, tp$basis)
round(ps$h2, 3)
#>  neut lymph  mono   eos 
#> 0.367 0.340 0.248 0.139
```

The two scales can give quite different answers, especially for rare
parts. A part that is 5% of the whole can barely vary in absolute terms,
so its *proportion* can have low heritability while the log-ratios
involving it are clearly heritable. Neither answer is wrong; they
describe different traits. Choose the scale that matches the biological
question, and say which one you report.

The delta method can be badly off for rare parts, which is why `exact`
is the default:

``` r

rare <- comp_params(c(neut = 0.5, lymph = 0.3, mono = 0.195, eos = 0.005),
                    var_amount = 1)
set.seed(3)
round(rbind(
  exact = comp_to_proportion(rare$mu, rare$VA, rare$VR, rare$basis)$h2,
  delta = comp_to_proportion(rare$mu, rare$VA, rare$VR, rare$basis,
                             method = "delta")$h2), 3)
#>        neut lymph  mono   eos
#> exact 0.352 0.327 0.245 0.080
#> delta 0.383 0.364 0.284 0.183
```

### Genetic correlations and closure

Genetic correlations between proportions (`rG_prop`) describe how two
percentages, as measured, move together genetically. Part of each is
forced by closure, as in Section 2: the genetic covariances of one part
with all the others add up to minus its own genetic variance.

A genetic correlation between two *single parts* that is free of closure
cannot be estimated, because proportions carry no information about
absolute amounts. What can be estimated is the genetic correlation
between log-ratios, such as each cell type against a common reference,
or between balances of a partition you chose.
[`compQG()`](https://alexisgarretson.com/compQG/reference/compQG.md)
gives these with `logratios =` and `coords = TRUE` (see
[`vignette("reading-output")`](https://alexisgarretson.com/compQG/articles/reading-output.md)
and
[`vignette("custom-bases")`](https://alexisgarretson.com/compQG/articles/custom-bases.md)).

## 7. Zeros

A zero has no logarithm, so a composition with a zero part has no
log-ratio coordinates. Zeros are common for rare parts in count data: a
200-cell differential may simply not include an eosinophil.

[`fit_comp_animal()`](https://alexisgarretson.com/compQG/reference/fit_comp_animal.md)
stops when the data contain zeros, says where they are, and suggests a
line to replace them.
[`comp_replace_zeros()`](https://alexisgarretson.com/compQG/reference/comp_replace_zeros.md)
offers two methods:

``` r

Y <- rbind(c(neut = 120, lymph = 75, mono = 5, eos = 0),
           c(neut = 90, lymph = 95, mono = 12, eos = 3))
comp_replace_zeros(Y, delta = 1e-3)          # multiplicative
#> Warning: Rows of `Y` rescaled to sum to 1 (row sums range from 200 to 200).
#> Replacing 1 zeros in 1 rows (eos: 1).
#>        neut    lymph     mono   eos
#> [1,] 0.5994 0.374625 0.024975 0.001
#> [2,] 0.4500 0.475000 0.060000 0.015
comp_replace_zeros(Y, method = "squeeze")    # Smithson and Verkuilen
#> Warning: Rows of `Y` rescaled to sum to 1 (row sums range from 200 to 200).
#> Replacing 1 zeros in 1 rows (eos: 1).
#>       neut  lymph   mono    eos
#> [1,] 0.425 0.3125 0.1375 0.1250
#> [2,] 0.350 0.3625 0.1550 0.1325
```

The multiplicative method (Martin-Fernandez et al. 2003) puts `delta` in
place of each zero and shrinks the other parts of that row, leaving
their ratios unchanged. The squeeze moves every row slightly toward the
equal composition; it needs no tuning value but changes all ratios a
little. Either choice affects log-ratios that involve the replaced part,
and `delta` sets how extreme those log-ratios are. When many records
have zeros in the same part, check that conclusions hold for several
values of `delta`, or consider merging that part with a related one.

## 8. Summary

Include every part, including any remainder such as water in milk or
“other” cell types, because leaving one out changes every log-ratio. Do
not fit proportions one at a time and compare the results, since closure
ties them together. Report which scale each result is on, prefer
basis-free summaries unless the basis was chosen on purpose, and check
that results hold under other ways of replacing zeros.

## References

- Aitchison J (1986). *The Statistical Analysis of Compositional Data*.
  Chapman and Hall.
- Egozcue JJ, Pawlowsky-Glahn V, Mateu-Figueras G, Barceló-Vidal C
  (2003). Isometric logratio transformations for compositional data
  analysis. *Mathematical Geology* 35:279-300.
  [doi:10.1023/A:1023818214614](https://doi.org/10.1023/A:1023818214614)
- Hron K, Filzmoser P, Thompson K (2012). Linear regression with
  compositional explanatory variables. *Journal of Applied Statistics*
  39:1115-1128.
  [doi:10.1080/02664763.2011.644268](https://doi.org/10.1080/02664763.2011.644268)
- Martín-Fernández JA, Barceló-Vidal C, Pawlowsky-Glahn V (2003).
  Dealing with zeros and missing values in compositional data sets using
  nonparametric imputation. *Mathematical Geology* 35:253-278.
  [doi:10.1023/A:1023866030544](https://doi.org/10.1023/A:1023866030544)
- Pawlowsky-Glahn V, Egozcue JJ, Tolosana-Delgado R (2015). *Modeling
  and Analysis of Compositional Data*. Wiley.
- Smithson M, Verkuilen J (2006). A better lemon squeezer?
  Maximum-likelihood regression with beta-distributed dependent
  variables. *Psychological Methods* 11:54-71.
  [doi:10.1037/1082-989X.11.1.54](https://doi.org/10.1037/1082-989X.11.1.54)
