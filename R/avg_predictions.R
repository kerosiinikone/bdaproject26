# Marginal effects for the reported models: average predicted P(low trust, k<=3)
# by covariate level, averaged over the observed distribution of all other
# covariates (G-computation via marginaleffects::avg_predictions). This replaces
# the conditional_effects figure (which fixes other covariates at a reference)
# with a population-average quantity that answers the research question directly.
suppressMessages({
  library(brms)
  library(marginaleffects)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

# categorical covariates -> faceted pointrange of average predictions
avg_pred_cat <- function(fit, covars, base_rate) {
  d <- fit$data
  preds <- lapply(covars, function(v) {
    avg_predictions(fit, by = v, newdata = d) |>
      as.data.frame() |>
      transmute(covariate = v, level = as.character(.data[[v]]),
                estimate, conf.low, conf.high)
  }) |> bind_rows()
  preds$level <- factor(preds$level, levels = unique(preds$level))

  ggplot(preds, aes(x = estimate, y = level)) +
    geom_vline(xintercept = base_rate, linetype = "dashed", colour = "grey50") +
    geom_pointrange(aes(xmin = conf.low, xmax = conf.high)) +
    facet_grid(covariate ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
    labs(x = "Average predicted P(low trust, k \u2264 3)", y = NULL) +
    theme_bw() +
    theme(strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, face = "bold"),
          strip.background = element_rect(fill = "grey95"))
}

# continuous covariate (m3 age) -> average predictions over a grid, as a curve
avg_pred_num <- function(fit, var, base_rate) {
  rng <- range(fit$data[[var]])
  grid <- round(seq(rng[1], rng[2], length.out = 40))
  # counterfactually set age to each grid value for every row, then average
  preds <- avg_predictions(fit, variables = setNames(list(grid), var),
                           by = var, newdata = fit$data) |> as.data.frame()
  preds[[var]] <- as.numeric(as.character(preds[[var]]))
  ggplot(preds, aes(x = .data[[var]], y = estimate)) +
    geom_hline(yintercept = base_rate, linetype = "dashed", colour = "grey50") +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2) +
    geom_line() +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    labs(x = var, y = "Average predicted P(low trust, k \u2264 3)") +
    theme_bw()
}

models <- list(
  m1 = list(cat = c("gender", "age", "econ_f", "edu", "language", "living")),
  m2 = list(cat = c("gender", "age", "econ_f", "edu", "language", "living")),
  m3 = list(cat = c("gender", "econ", "edu", "language", "living"), num = "age_num")
)

for (nm in names(models)) {
  fit <- readRDS(here::here("output", "fits", paste0(nm, ".rds")))
  res_dir <- here::here("output", nm)
  dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
  base_rate <- mean(fit$data$low3)

  p <- avg_pred_cat(fit, models[[nm]]$cat, base_rate)
  if (!is.null(models[[nm]]$num)) {
    p <- p / avg_pred_num(fit, models[[nm]]$num, base_rate) +
      plot_layout(heights = c(3, 1))
  }
  p <- p + plot_annotation(
    caption = "Averaged over the observed distribution of all other covariates (95% CrI). Dashed line = overall sample rate.")

  ggsave(file.path(res_dir, "coef_avg_predictions.png"), p,
         width = 8, height = if (is.null(models[[nm]]$num)) 7 else 8.5, dpi = 150)
  cat("saved:", file.path(res_dir, "coef_avg_predictions.png"), "\n")
}
