#' Plot heritabilities, genetic correlations and g_max
#'
#' Plots a [compQG()] summary with base graphics.
#'
#' * `type = "forest"`: posterior medians with credible intervals, one
#'   panel per kind of summary (see `sections`). In a model with `by`,
#'   each group gets its own colour.
#' * `type = "gmax"`: the loadings of the main axis of genetic variation
#'   on each part (clr scale), with credible intervals. Parts that load
#'   with the same sign shift together genetically, relative to the rest.
#' * `type = "partition"`: stacked bars of the share of each log-ratio's
#'   variance due to each component: additive genetic (h2), each extra
#'   random effect (such as `maternal`, `permanent` or a batch), the
#'   covariates when `fixed_variance = "include"`, and the residual. In a
#'   model with `by` or `age`, one panel per log-ratio with a bar per group
#'   or age.
#' * `type = "age"`: for a random regression model (`fit_comp_animal(age
#'   = )`), the additive genetic variance (`VA_logratio`) and heritability
#'   of each log-ratio against age, with credible bands and the number of
#'   records at each age.
#'
#' Colours come from the Okabe-Ito palette, which stays distinct with
#' the common forms of colour blindness.
#'
#' @param x A `compQG_summary` from [compQG()].
#' @param type `"forest"`, `"gmax"`, `"partition"` or `"age"`.
#' @param sections For `type = "forest"`, which kinds of summary to show,
#'   one panel each. Names as in the printed summary: `"logratio"`
#'   (log-ratio h2), `"total"` (total heritability with maternal effects),
#'   `"h2_prop"`, `"rG_prop"`, `"range"`, `"fixed"`,
#'   `"other"`, `"cross"`, `"trait_h2"`, `"trait_obs"`, `"trait_r2"`,
#'   `"trait_prop"`, `"trait_lr"`, `"traits"`, `"user_logratio"`,
#'   `"coord"`. The default shows log-ratio heritabilities and, when the
#'   model has outside traits, their heritability and their genetic
#'   correlations with the log-ratios.
#' @param parameters Optional regular expression; only rows whose
#'   parameter name matches are shown. For `type = "partition"` and
#'   `"age"`, matched against the log-ratio, such as `"neut/lymph"`.
#' @param cols Colours: one per group in a `by` model, or one per part for
#'   `type = "gmax"`. Default: Okabe-Ito.
#' @param ... Passed to [graphics::plot.default()] for each panel.
#' @return `x`, invisibly.
#' @examples
#' \donttest{
#' ped <- simulate_pedigree(n_gen = 3, n_per_gen = 200, n_sires = 20)
#' dat <- simulate_comp(ped, comp_params(c(a = 0.5, b = 0.3, c = 0.2)))
#' fit <- fit_comp_animal(dat, c("a", "b", "c"), ped,
#'                        nitt = 3000, burnin = 1000, thin = 10)
#' s <- compQG(fit, seed = 1)
#' plot(s)
#' plot(s, sections = c("logratio", "h2_prop", "rG_prop"))
#' plot(s, type = "gmax")
#' }
#' @family results
#' @export
plot.compQG_summary <- function(x, type = c("forest", "gmax", "partition",
                                             "age"),
                                sections = NULL, parameters = NULL,
                                cols = NULL, ...) {
  type <- match.arg(type)
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  if (!is.null(parameters) && type %in% c("forest", "gmax")) {
    df <- df[grepl(parameters, df$parameter), ]
  }
  if (!nrow(df)) stop("No rows to plot.", call. = FALSE)
  # A `by` model prefixes each group's rows with "group:".
  has_group <- grepl("^[^:\\[]+:", df$parameter)
  df$group <- ifelse(has_group, sub(":.*$", "", df$parameter), "")
  df$bare <- sub("^[^:\\[]+:", "", df$parameter)
  df$section <- summary_section(df$bare)
  if (type %in% c("partition", "age")) {
    df$lr <- ifelse(grepl("_logratio\\[", df$bare),
                    sub("^.*\\[(.*)\\]$", "\\1", df$bare), NA)
    keep_lr <- unique(stats::na.omit(df$lr))
    if (!is.null(parameters)) keep_lr <- keep_lr[grepl(parameters, keep_lr)]
    if (!length(keep_lr)) stop("No log-ratios to plot.", call. = FALSE)
    if (type == "age" && is.null(attr(x, "ages"))) {
      stop("`type = \"age\"` needs a random regression model ",
           "(fit_comp_animal(age = ...)).", call. = FALSE)
    }
    old <- save_plot_par()
    on.exit(graphics::par(old), add = TRUE)
    if (type == "age") {
      plot_age(df, keep_lr, attr(x, "ages"), attr(x, "age_counts"), cols,
               ...)
    } else {
      plot_partition(df, keep_lr, attr(x, "fixed_variance"), cols, ...)
    }
    return(invisible(x))
  }
  if (type == "gmax") {
    if (!any(startsWith(df$bare, "gmax["))) {
      stop("No g_max rows in this summary.", call. = FALSE)
    }
    old <- save_plot_par()
    on.exit(graphics::par(old), add = TRUE)
    plot_gmax(df, cols, ...)
  } else {
    if (is.null(sections)) {
      sections <- c("logratio", "trait_h2", "trait_obs", "trait_lr")
      sections <- sections[sections %in% df$section]
      if (!length(sections)) sections <- unique(df$section)[1]
    }
    missing <- setdiff(sections, df$section)
    if (length(missing)) {
      stop("No rows for section(s): ", paste(missing, collapse = ", "),
           ". Available: ", paste(unique(df$section), collapse = ", "), ".",
           call. = FALSE)
    }
    # Expected counts and prevalences are on another scale from
    # heritabilities, so only h2 is drawn for the observed scale.
    df <- df[df$section %in% sections & !startsWith(df$bare, "mean_obs_"), ]
    groups <- unique(df$group)
    if (is.null(cols)) cols <- okabe_ito(length(groups))
    old <- save_plot_par()
    on.exit(graphics::par(old), add = TRUE)
    plot_forest(df, sections, groups, cols, ...)
  }
  invisible(x)
}

# Save only the settings the plot helpers change. Restoring all of
# par(no.readonly = TRUE) fails when the device is small, because the
# saved plot size ("pin") can be negative. Resetting mfrow also clears
# layout() and fig.
save_plot_par <- function() {
  graphics::par(c("mfrow", "mar", "mgp", "las", "tcl", "oma"))
}

# The Okabe-Ito palette, starting with blue.
okabe_ito <- function(n) {
  pal <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9",
           "#D55E00", "#F0E442", "#000000")
  rep_len(pal, n)
}

# Bold panel heading "A  Title", left aligned.
panel_title <- function(i, title) {
  graphics::title(main = paste0(LETTERS[i], "  ", title), adj = 0,
                  font.main = 2, cex.main = 1)
}

panel_titles <- c(
  range = "Range of heritability over log-contrasts",
  gmax = "g_max",
  logratio = "Heritability of each log-ratio",
  total = "Total heritability (direct + maternal)",
  va_logratio = "Evolvability",
  other = "Share of variance from other random effects",
  fixed = "Variance explained by covariates",
  h2_prop = "Heritability of each proportion",
  repeatability = "Repeatability",
  rG_prop = "Genetic correlation between proportions",
  cross = "Genetic correlation between groups",
  trait_h2 = "Heritability of outside traits (latent scale)",
  trait_obs = "Outside traits on the observed scale",
  trait_r2 = "Genetic R-squared of outside traits",
  trait_prop = "Genetic correlation: trait ~ proportion",
  trait_lr = "Genetic correlation: trait ~ log-ratio",
  traits = "Genetic correlation between outside traits",
  user_logratio = "Log-ratios you named",
  coord = "ilr coordinates",
  misc = "Other summaries"
)

plot_forest <- function(df, sections, groups, cols, ...) {
  # Panel heights follow the number of rows in each.
  n_rows <- vapply(sections, function(s)
    length(unique(df$bare[df$section == s])), integer(1))
  graphics::layout(matrix(seq_along(sections)), heights = n_rows + 2)
  ng <- length(groups)
  # Inside a panel, label rows by what is in the brackets, unless that
  # leaves two rows with the same label.
  short <- sub("^[^\\[]+\\[(.*)\\]$", "\\1", df$bare)
  dup <- tapply(seq_len(nrow(df)), df$section, function(i) {
    u <- unique(df$bare[i])
    anyDuplicated(sub("^[^\\[]+\\[(.*)\\]$", "\\1", u)) > 0
  })
  df$label <- ifelse(dup[df$section], df$bare, short)
  graphics::par(mar = c(3, max(8, 0.55 * max(nchar(df$label))), 2.5, 1),
                mgp = c(1.8, 0.5, 0), las = 1, tcl = -0.3,
                oma = c(if (ng > 1) 2 else 0, 0, 0, 0))
  offset <- if (ng > 1) seq(0.2, -0.2, length.out = ng) else 0
  for (i in seq_along(sections)) {
    d <- df[df$section == sections[i], ]
    rows <- unique(d$bare)
    y <- rev(seq_along(rows))[match(d$bare, rows)] +
      offset[match(d$group, groups)]
    is_cor <- grepl("^rG", d$bare[1])
    xlim <- if (is_cor) c(-1, 1) else
      range(0, d$lower, d$upper, na.rm = TRUE)
    graphics::plot.default(NA, xlim = xlim, ylim = c(0.5, length(rows) + 0.5),
                           yaxt = "n", xlab = "", ylab = "", bty = "l", ...)
    graphics::axis(2, at = rev(seq_along(rows)),
                   labels = d$label[match(rows, d$bare)], cex.axis = 0.8)
    graphics::abline(v = 0, col = "grey70", lty = 2)
    col <- cols[match(d$group, groups)]
    graphics::segments(d$lower, y, d$upper, y, col = col, lwd = 2)
    graphics::points(d$estimate, y, pch = 19, col = col)
    panel_title(i, panel_titles[[sections[i]]])
  }
  if (ng > 1) {
    # Legend along the bottom of the whole figure.
    graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0),
                  mar = c(0, 0, 0, 0), new = TRUE)
    graphics::plot.new()
    graphics::legend("bottom", legend = ifelse(nzchar(groups), groups,
                                               "between groups"),
                     col = cols[seq_len(ng)], pch = 19, lwd = 2, bty = "n",
                     horiz = TRUE, cex = 0.9, xpd = NA)
  }
}

plot_gmax <- function(df, cols, ...) {
  d <- df[startsWith(df$bare, "gmax["), ]
  groups <- unique(d$group)
  graphics::par(mfrow = c(length(groups), 1), mar = c(3, 4, 2.5, 1),
                mgp = c(2, 0.5, 0), las = 1, tcl = -0.3)
  for (i in seq_along(groups)) {
    dg <- d[d$group == groups[i], ]
    parts <- sub("^gmax\\[(.*)\\]$", "\\1", dg$bare)
    pc <- if (is.null(cols)) okabe_ito(length(parts)) else
      rep_len(cols, length(parts))
    share <- df$estimate[df$bare == "gmax_share" & df$group == groups[i]]
    ylim <- range(0, dg$lower, dg$upper, na.rm = TRUE)
    mid <- graphics::barplot(dg$estimate, names.arg = parts, col = pc,
                             border = NA, ylim = ylim,
                             ylab = "Loading (clr scale)", ...)
    graphics::arrows(mid, dg$lower, mid, dg$upper, angle = 90, code = 3,
                     length = 0.04)
    graphics::abline(h = 0)
    title <- paste0("g_max loadings",
                    if (length(share)) paste0(" (", round(100 * share),
                                              "% of genetic variance)"),
                    if (nzchar(groups[i])) paste0(", ", groups[i]))
    panel_title(i, title)
  }
}

#' Tidy a compositional animal model
#'
#' Methods for the `tidy()` generic from the generics package (used by
#' broom): one row per summary, with columns `term`, `estimate` (posterior
#' median), `conf.low`, `conf.high` (highest posterior density interval),
#' `ess`, `section` (the kind of summary, as in the printed output) and
#' `group` (the `by` group, or `NA`).
#'
#' @param x A `comp_animal` fit, or a summary from [compQG()].
#' @param conf.level Probability mass of the interval. For a summary,
#'   its own level is used.
#' @param ... Passed to [compQG()], for example `seed`, `coords` or
#'   `observed`.
#' @return A data frame (a tibble if the tibble package is installed).
#' @family results
#' @name tidy.comp_animal
#' @exportS3Method generics::tidy
tidy.comp_animal <- function(x, conf.level = 0.95, ...) {
  tidy.compQG_summary(compQG(x, prob = conf.level, ...))
}

#' @rdname tidy.comp_animal
#' @exportS3Method generics::tidy
tidy.compQG_summary <- function(x, ...) {
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  has_group <- grepl("^[^:\\[]+:", df$parameter)
  bare <- sub("^[^:\\[]+:", "", df$parameter)
  out <- data.frame(term = df$parameter, estimate = df$estimate,
                    conf.low = df$lower, conf.high = df$upper, ess = df$ess,
                    section = summary_section(bare),
                    group = ifelse(has_group, sub(":.*$", "", df$parameter),
                                   NA_character_),
                    stringsAsFactors = FALSE)
  if (requireNamespace("tibble", quietly = TRUE)) out <- tibble::as_tibble(out)
  out
}

# Stacked variance shares of each log-ratio.
plot_partition <- function(df, lrs, fixed_variance, cols, ...) {
  d <- df[!is.na(df$lr) & df$lr %in% lrs, ]
  # Component of each row: genetic, an extra random effect, covariates.
  comp <- rep(NA_character_, nrow(d))
  comp[startsWith(d$bare, "h2_logratio[")] <- "genetic"
  other <- grepl("^prop_.+_logratio\\[", d$bare)
  comp[other] <- sub("^prop_(.+)_logratio\\[.*$", "\\1", d$bare[other])
  if (identical(fixed_variance, "include")) {
    comp[startsWith(d$bare, "R2_fixed_logratio[")] <- "covariates"
  }
  d$comp <- comp
  d <- d[!is.na(d$comp), ]
  comps <- unique(c("genetic", setdiff(d$comp, "genetic")))
  groups <- unique(d$group)
  if (is.null(cols)) {
    cols <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00",
              "#56B4E9", "#F0E442", "#000000")[seq_along(comps)]
  }
  cols <- c(rep_len(cols, length(comps)), "grey88")
  share <- function(g, l) {
    v <- vapply(comps, function(cp) {
      e <- d$estimate[d$group == g & d$lr == l & d$comp == cp]
      if (length(e)) e[1] else 0
    }, numeric(1))
    # Shares of R2_fixed are of the total variance, like the others.
    c(v, residual = max(0, 1 - sum(v)))
  }
  by_panel <- length(groups) > 1
  panels <- if (by_panel) lrs else ""
  n_pan <- length(panels)
  nc <- min(3, n_pan)
  graphics::layout(matrix(c(seq_len(n_pan), rep(0, nc * ceiling(n_pan / nc) -
                                                 n_pan)),
                          ncol = nc, byrow = TRUE))
  graphics::par(mar = c(4, 4, 2.5, 1), mgp = c(2, 0.5, 0), las = 1,
                tcl = -0.3, oma = c(2.5, 0, 0, 0))
  for (i in seq_along(panels)) {
    M <- if (by_panel) {
      vapply(groups, share, numeric(length(comps) + 1), l = panels[i])
    } else {
      vapply(lrs, share, numeric(length(comps) + 1), g = groups[1])
    }
    M <- matrix(M, nrow = length(comps) + 1)
    names_x <- if (by_panel) groups else lrs
    if (by_panel && all(grepl("=", groups))) names_x <- sub("^.*=", "", groups)
    graphics::barplot(M, names.arg = names_x, col = cols, border = "white",
                      ylim = c(0, 1), ylab = "Share of variance",
                      las = if (by_panel || max(nchar(names_x)) < 8) 1 else 2,
                      cex.names = 0.8, ...)
    panel_title(i, if (by_panel) paste0("log(", panels[i], ")")
                   else "Variance of each log-ratio")
  }
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0),
                mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot.new()
  graphics::legend("bottom", legend = c(comps, "residual"), fill = cols,
                   border = NA, bty = "n", horiz = TRUE, cex = 0.85,
                   xpd = NA)
}

# Genetic variance and heritability of each log-ratio against age.
plot_age <- function(df, lrs, ages, counts, cols, ...) {
  if (is.null(ages)) {
    stop("`type = \"age\"` needs a random regression model ",
         "(fit_comp_animal(age = ...)).", call. = FALSE)
  }
  if (is.null(cols)) cols <- okabe_ito(length(lrs))
  what <- c(VA_logratio = "Additive genetic variance",
            h2_logratio = "Heritability")
  graphics::layout(matrix(1:2))
  graphics::par(mar = c(3.5, 4, 2.5, 1), mgp = c(2, 0.5, 0), las = 1,
                tcl = -0.3, oma = c(if (length(lrs) > 1) 2 else 0, 0, 0, 0))
  for (i in seq_along(what)) {
    stat <- names(what)[i]
    rows <- lapply(lrs, function(l) {
      r <- df[df$bare == paste0(stat, "[", l, "]") & df$group %in%
                names(ages), ]
      r$age <- ages[r$group]
      r[order(r$age), ]
    })
    ylim <- range(0, unlist(lapply(rows, function(r) c(r$lower, r$upper))),
                  na.rm = TRUE)
    if (i == 1 && length(counts)) ylim[2] <- ylim[2] * 1.12
    graphics::plot.default(NA, xlim = range(ages), ylim = ylim,
                           xlab = "Age", ylab = what[[i]], bty = "l", ...)
    for (j in seq_along(rows)) {
      r <- rows[[j]]
      graphics::polygon(c(r$age, rev(r$age)), c(r$lower, rev(r$upper)),
                        col = grDevices::adjustcolor(cols[j], 0.2),
                        border = NA)
      graphics::lines(r$age, r$estimate, col = cols[j], lwd = 2)
      graphics::points(r$age, r$estimate, col = cols[j], pch = 19)
    }
    if (i == 1 && length(counts)) {
      n <- counts[match(as.character(ages), names(counts))]
      graphics::text(ages[!is.na(n)], ylim[2], n[!is.na(n)], cex = 0.75,
                     col = "grey30")
    }
    panel_title(i, paste(what[[i]], "of each log-ratio by age"))
  }
  if (length(lrs) > 1) {
    graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0),
                  mar = c(0, 0, 0, 0), new = TRUE)
    graphics::plot.new()
    graphics::legend("bottom", legend = paste0("log(", lrs, ")"),
                     col = cols, lwd = 2, pch = 19, bty = "n", horiz = TRUE,
                     cex = 0.85, xpd = NA)
  }
}

#' Plot a compositional animal model
#'
#' Summarises the fit with [compQG()] and plots the result with
#' [plot.compQG_summary()], or draws MCMC traces with `type = "trace"`.
#' To make several plots from one fit, call `s <- compQG(fit)` once and
#' plot `s`: each `plot(fit)` call recomputes the summaries.
#'
#' @param x A `comp_animal` fit from [fit_comp_animal()].
#' @param type `"forest"`, `"gmax"`, `"partition"`, `"age"`, or `"trace"`
#'   for trace and density plots of the variance components (`VCV`) and
#'   fixed effects (`Sol`). Default: `"age"` for a random regression
#'   model, otherwise `"forest"`.
#' @param sections,parameters,cols Passed to [plot.compQG_summary()].
#' @param ... Passed to [compQG()], for example `seed`, `ages`,
#'   `prop_method` or `observed`.
#' @return For summary plots, the [compQG()] summary, invisibly, so it can
#'   be reused; for `"trace"`, `x`, invisibly.
#' @family results
#' @export
plot.comp_animal <- function(x, type = NULL, sections = NULL,
                             parameters = NULL, cols = NULL, ...) {
  if (is.null(type)) type <- if (is.null(x$age)) "forest" else "age"
  type <- match.arg(type, c("forest", "gmax", "partition", "age", "trace"))
  if (type == "trace") {
    plot(x$model$VCV)
    plot(x$model$Sol)
    return(invisible(x))
  }
  s <- compQG(x, ...)
  plot(s, type = type, sections = sections, parameters = parameters,
       cols = cols)
  invisible(s)
}
