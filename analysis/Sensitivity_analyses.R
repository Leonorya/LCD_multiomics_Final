# Tables S25 and S26: residual diagnostics and sensitivity analyses of the time effects, and zero replacement for metagenomic
# and metatranscriptomic species.
# Input : results/preprocessed/<layer>.rds, results/time_model/<layer>.rds, results/clinical_association/model2.rds,
#         results/remission/remission.rds, data/enrolled.csv, data/omics/<metagenome and metatranscriptome>.csv
# Output: results/sensitivity/*.rds
source("analysis/utils.R")

# ---------------- Part 1: settings ----------------
ZERO_LAYERS <- c("fecal_metagenome", "fecal_metatranscriptome")
WEIGHT_COVARIATES <- c("factor(diet_group)", "age", "factor(sex)", "bmi", "hba1c")   # baseline values in data/enrolled.csv

# ---------------- Part 2: residual diagnostics and alternative time models (Table S25) ----------------
# Conditional residuals of the time model: skewness, excess kurtosis and Brown-Forsythe test across visits.
# Overall time effect refitted with Kenward-Roger degrees of freedom (REML), after rank-based inverse normal transformation
# of the feature, and with an additional random slope for time (weeks / 24).
time_diagnostics <- function(y, meta) {
  d <- model_frame(y, meta); d$week <- as.numeric(as.character(d$visit)) / 24
  d <- d[stats::complete.cases(d), ]; d$visit <- droplevels(d$visit)
  out <- c(skewness = NA, excess_kurtosis = NA, p_brown_forsythe = NA, p_kr = NA, p_int = NA, p_slope = NA)
  ctl <- lme4::lmerControl(optimizer = "bobyqa")
  fit <- tryCatch(suppressMessages(lmerTest::lmer(y ~ visit + age + sex + diet + (1 | id), data = d, REML = FALSE, control = ctl)),
                  error = function(e) NULL)
  if (is.null(fit)) return(out)
  e <- stats::residuals(fit); z <- (e - mean(e)) / stats::sd(e)
  out["skewness"] <- mean(z^3); out["excess_kurtosis"] <- mean(z^4) - 3
  deviation <- abs(e - stats::ave(e, d$visit, FUN = stats::median))
  out["p_brown_forsythe"] <- stats::anova(stats::lm(deviation ~ d$visit))[1, "Pr(>F)"]
  refit <- function(formula, reml, ddf) tryCatch(stats::anova(suppressWarnings(suppressMessages(
      lmerTest::lmer(formula, data = d, REML = reml, control = ctl))), type = 3, ddf = ddf)["visit", "Pr(>F)"], error = function(e) NA)
  out["p_kr"] <- refit(y ~ visit + age + sex + diet + (1 | id), TRUE, "Kenward-Roger")
  d$y_int <- stats::qnorm((rank(d$y) - 0.5) / nrow(d))
  out["p_int"] <- refit(y_int ~ visit + age + sex + diet + (1 | id), FALSE, "Satterthwaite")
  out["p_slope"] <- refit(y ~ visit + age + sex + diet + (1 + week | id), FALSE, "Satterthwaite")
  out
}
diagnostics <- rbind_list(lapply(LAYERS, function(layer) {
  prep <- load_layer(layer)
  fits <- par_map(colnames(prep$z), function(id, z, meta) time_diagnostics(z[, id], meta), z = prep$z, meta = prep$metadata,
                  packages = c("lme4", "lmerTest", "pbkrtest"))
  res <- data.frame(layer = layer, feature_id = colnames(prep$z), rbind_list(fits))
  for (k in c("kr", "int", "slope")) res[[paste0("fdr_", k)]] <- stats::p.adjust(res[[paste0("p_", k)]], "BH")   # within layer
  res$time_responsive <- res$feature_id %in% time_responsive_ids(layer)
  res
}))

# ---------------- Part 3: inverse probability weighting for withdrawal (Table S25) ----------------
# Stabilized weights: inverse probability of completing the intervention (all enrolled participants) and, for the fecal layers,
# also of inclusion in the fecal analyses (participants who completed), from logistic models on diet group, age, sex, and
# baseline BMI and HbA1c.
enrolled <- read.csv(file.path(DATA_DIR, "enrolled.csv"))
blood_ids <- unique(load_layer("serum_proteome")$metadata$participant_id)
stool_ids <- unique(load_layer("fecal_metagenome")$metadata$participant_id)
stabilized_weight <- function(d, outcome) {
  fit <- stats::glm(stats::reformulate(WEIGHT_COVARIATES, outcome), family = stats::binomial, data = d)
  mean(d[[outcome]]) / stats::fitted(fit)
}
enrolled$completed <- as.integer(enrolled$participant_id %in% blood_ids)
enrolled$w_blood <- stabilized_weight(enrolled, "completed")
completers <- enrolled[enrolled$completed == 1, ]
completers$fecal <- as.integer(completers$participant_id %in% stool_ids)
completers$w_stool <- completers$w_blood * stabilized_weight(completers, "fecal")

# Weighted least squares omics_z ~ visit + age + sex + diet with participant-clustered (CR1) sandwich variance; overall time
# effect by Wald F test with (3, G - 1) degrees of freedom, G = number of participants.
weighted_time_model <- function(y, meta, w) {
  X <- stats::model.matrix(~ factor(visit, levels = VISITS) + age + factor(sex) + factor(diet_group), meta)
  ok <- is.finite(y); X <- X[ok, , drop = FALSE]; y <- y[ok]; w <- w[ok]; id <- meta$participant_id[ok]
  bread <- solve(crossprod(X, w * X)); beta <- drop(bread %*% crossprod(X, w * y)); e <- drop(y - X %*% beta)
  scores <- rowsum(X * (w * e), id)
  G <- nrow(scores); n <- nrow(X); k <- 2:4
  V <- G / (G - 1) * (n - 1) / (n - ncol(X)) * bread %*% crossprod(scores) %*% bread
  f <- drop(t(beta[k]) %*% solve(V[k, k], beta[k])) / 3
  c(beta_w24 = beta[[4]], f = f, p = stats::pf(f, 3, G - 1, lower.tail = FALSE))
}
weighted <- rbind_list(lapply(LAYERS, function(layer) {
  prep <- load_layer(layer); meta <- prep$metadata; tm <- load_time(layer)
  w <- completers[[if (layer %in% BLOOD_LAYERS) "w_blood" else "w_stool"]][match(meta$participant_id, completers$participant_id)]
  fits <- lapply(colnames(prep$z), function(id) weighted_time_model(prep$z[, id], meta, w))
  res <- data.frame(layer = layer, feature_id = colnames(prep$z), rbind_list(fits))
  i <- match(res$feature_id, tm$feature_id)
  res$beta_w24_main <- tm$beta_w24[i]; res$time_responsive <- tm$time_responsive[i]
  res
}))

time_sensitivity <- function(d, wt) {
  tr <- d$time_responsive; q <- wt$time_responsive
  data.frame(features = nrow(d),
             abs_skewness = sprintf("%.2f (%.2f to %.2f)", stats::median(abs(d$skewness), na.rm = TRUE),
                                    stats::quantile(abs(d$skewness), 0.25, na.rm = TRUE), stats::quantile(abs(d$skewness), 0.75, na.rm = TRUE)),
             excess_kurtosis = sprintf("%.2f (%.2f to %.2f)", stats::median(d$excess_kurtosis, na.rm = TRUE),
                                       stats::quantile(d$excess_kurtosis, 0.25, na.rm = TRUE), stats::quantile(d$excess_kurtosis, 0.75, na.rm = TRUE)),
             unequal_variance_pct = 100 * mean(is_sig(d$p_brown_forsythe)),
             time_responsive = sum(tr),
             retained_kr_pct = 100 * mean(is_sig(d$fdr_kr[tr])), retained_int_pct = 100 * mean(is_sig(d$fdr_int[tr])),
             retained_slope_pct = 100 * mean(is_sig(d$fdr_slope[tr])),
             ipw_cor_beta_w24 = stats::cor(wt$beta_w24, wt$beta_w24_main, use = "complete.obs"),
             ipw_same_direction_pct = 100 * mean(sign(wt$beta_w24[q]) == sign(wt$beta_w24_main[q])))
}
summary_s25 <- rbind(rbind_list(lapply(LAYERS, function(layer)
                       data.frame(layer = layer, time_sensitivity(diagnostics[diagnostics$layer == layer, ], weighted[weighted$layer == layer, ])))),
                     data.frame(layer = "All layers", time_sensitivity(diagnostics, weighted)))
saveRDS(list(diagnostics = diagnostics, weighted = weighted, weights = completers, summary = summary_s25),
        result_path("sensitivity", "time_model.rds"))

# ---------------- Part 4: zero replacement for metagenomic and metatranscriptomic species (Table S26) ----------------
# Zeros replaced by half of the smallest non-zero abundance of each species before the CLR transformation; the time,
# clinical trait and remission models are refitted and compared with the main analysis.
model2 <- read_result("clinical_association", "model2.rds")$model2
remission_main <- read_result("remission", "remission.rds")$remission
zero_replacement <- rbind_list(lapply(ZERO_LAYERS, function(layer) {
  prep <- load_layer(layer); meta <- prep$metadata
  omics <- read.csv(file.path(DATA_DIR, "omics", paste0(layer, ".csv")), check.names = FALSE)
  x <- as.matrix(omics[match(meta$sample_id, omics$sample_id), colnames(prep$z), drop = FALSE])
  for (j in seq_len(ncol(x))) x[x[, j] == 0, j] <- min(x[x[, j] > 0, j]) / 2
  z <- baseline_zscore(transform_layer(x, "clr"), meta$visit)$z
  tr <- time_responsive_ids(layer)

  time_p <- unlist(par_map(colnames(z), function(id, z, meta) fit_time_lmm(z[, id], meta)[["p_global"]], z = z, meta = meta))
  time_fdr <- stats::setNames(stats::p.adjust(time_p, "BH"), colnames(z))

  main_clin <- model2[model2$layer == layer & is_sig(model2$fdr), ]
  clin_beta <- vapply(seq_len(nrow(main_clin)), function(i) {
    y <- baseline_zscore_vector(meta[[main_clin$trait[i]]], meta$visit)
    fit_trait_lmm(y, z[, main_clin$feature_id[i]], meta)[["beta"]]
  }, numeric(1))

  rf <- remission_frame(meta)
  main_rem <- remission_main[remission_main$layer == layer & is_sig(remission_main$p), ]
  rem_beta <- vapply(main_rem$feature_id, function(id) fit_remission_lmm(z[rf$keep, id], rf$data)[["beta"]], numeric(1))

  data.frame(layer = layer, time_responsive = length(tr), retained_time_pct = 100 * mean(is_sig(time_fdr[tr])),
             clinical_associations = nrow(main_clin), clinical_same_direction_pct = 100 * mean(sign(clin_beta) == sign(main_clin$beta)),
             remission_associations = nrow(main_rem), remission_same_direction_pct = 100 * mean(sign(rem_beta) == sign(main_rem$beta)))
}))
saveRDS(zero_replacement, result_path("sensitivity", "zero_replacement.rds"))
