## ===========================================================================
## 23_JMbayes2.R  -  route C: JMbayes2 (MCMC) with the seed-2026 imputed dropout
## times, DEVELOPMENT half. Baseline: degree-0 B-spline (piecewise constant) with
## knots at 0, 1, 2, 4, 6, 8. Chains are lengthened (JMB_ITER) until R-hat <= 1.01
## for EVERY parameter, every element of D included. Priors read from the fit.
## ===========================================================================
SCRIPT <- "23_JMbayes2"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JMbayes2); library(coda) })
say("==== ", SCRIPT, " started; JMbayes2 ", as.character(utils::packageVersion("JMbayes2")))
d <- read_dev()
sv <- d$surv; sv$Tfit <- ifelse(sv$Event == 1, sv$T, HORIZON + CENS_EPS)
lo <- d$long; lo$PatientKey <- factor(lo$PatientKey, levels = sv$PatientKey)
lo <- lo[order(lo$PatientKey, lo$week), ]
sv$PatientKey <- factor(sv$PatientKey, levels = levels(lo$PatientKey))

lmeFit <- lme(PANSS ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) + Hal + Dose,
              random = ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) | PatientKey,
              data = lo, method = "ML", control = lmeControl(opt = "optim", maxIter = 500, msMaxIter = 500))
coxFit <- coxph(Surv(Tfit, Event) ~ Hal + Dose, data = sv)
KN <- c(sqrt(.Machine$double.eps), 1, 2, 4, 6, HORIZON + 2 * CENS_EPS)   # JMbayes2's convention for the outer knots

## R-hat and effective sample size for every parameter, from the stored chains
chain_stats <- function(fit) {
  out <- list()
  for (b in names(fit$mcmc)) {
    m <- fit$mcmc[[b]]; if (is.null(m) || !length(m)) next
    if (!is.list(m) || is.data.frame(m)) m <- list(m)
    ## plain numeric matrices first: JMbayes2's stored chains carry an old mcmc class
    ml <- coda::mcmc.list(lapply(m, function(x) { x <- as.matrix(unclass(x)); attr(x, "mcpar") <- NULL
      coda::mcmc(matrix(as.numeric(x), nrow(x), ncol(x), dimnames = list(NULL, colnames(x)))) }))
    nm <- colnames(ml[[1]]); if (is.null(nm)) nm <- paste0(b, seq_len(ncol(as.matrix(ml[[1]]))))
    keep <- apply(as.matrix(ml[[1]]), 2, stats::var) > 0          # drop constant columns
    if (!any(keep)) next
    ml <- coda::mcmc.list(lapply(ml, function(x) coda::mcmc(as.matrix(x)[, keep, drop = FALSE])))
    rh <- coda::gelman.diag(ml, autoburnin = FALSE, multivariate = FALSE)$psrf[, 1]
    es <- coda::effectiveSize(ml); all_ <- as.matrix(do.call(rbind, lapply(ml, as.matrix)))
    out[[b]] <- data.frame(block = b, parameter = paste0(b, ": ", nm[keep]), mean = colMeans(all_),
                           sd = apply(all_, 2, stats::sd), q025 = apply(all_, 2, stats::quantile, 0.025),
                           q975 = apply(all_, 2, stats::quantile, 0.975), Rhat = unname(rh), ESS = unname(es))
  }
  do.call(rbind, out)
}

fit <- NULL; cs <- NULL
for (it in JMB_ITER) {
  f <- file.path(DIR_MOD, paste0("JMbayes2_iter", it, ".rds"))
  if (file.exists(f)) { fit <- readRDS(f); say("  using saved fit with n_iter = ", it) } else {
    t0 <- Sys.time()
    say("  fitting with ", JMB_CHAINS, " chains x n_iter ", it, " (burn-in ", round(it * JMB_BURNIN_FRAC), ", thin ", JMB_THIN, ")")
    fit <- jm(coxFit, lmeFit, time_var = "week",
              functional_forms = list("PANSS" = ~ value(PANSS) + slope(PANSS)),
              Bsplines_degree = 0, base_hazard_segments = length(KN) - 1, knots = list(KN),
              n_chains = JMB_CHAINS, n_iter = it, n_burnin = round(it * JMB_BURNIN_FRAC), n_thin = JMB_THIN,
              cores = JMB_CHAINS, seed = SEED_MCMC)
    attr(fit, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    saveRDS(fit, f)
    say(sprintf("    done in %.1f min", attr(fit, "minutes")))
  }
  cs <- chain_stats(fit)
  worst <- cs[which.max(cs$Rhat), ]
  say(sprintf("    n_iter %d: largest R-hat %.4f (%s); smallest ESS %.0f; R-hat of D elements up to %.4f",
              it, worst$Rhat, worst$parameter, min(cs$ESS), max(cs$Rhat[cs$block == "D"])))
  if (max(cs$Rhat) <= RHAT_MAX) break
}
cs$n_iter <- it
must("D" %in% cs$block && sum(cs$block == "D") == 10, "R-hat computed for all 10 elements of D")
writeLines(basename(f), file.path(DIR_MOD, "JMbayes2_final_fit.txt"))
utils::write.csv(cs, file.path(DIR_MOD, "JMbayes2_chain_stats.csv"), row.names = FALSE)
write_table(data.frame(n_iter = it, chains = JMB_CHAINS, thin = JMB_THIN, max_Rhat = round(max(cs$Rhat), 4),
                       max_Rhat_D = round(max(cs$Rhat[cs$block == "D"]), 4), min_ESS = round(min(cs$ESS)),
                       parameter_worst = cs$parameter[which.max(cs$Rhat)], minutes = round(attr(fit, "minutes"), 1)),
            "T_JMbayes2_convergence", caption = "JMbayes2: convergence over all parameters, D included")

## priors, read from the fitted object
writeLines(c("JMbayes2 priors, as stored in the fitted object (fit$priors)", "",
             capture.output(str(fit$priors, give.attr = FALSE, vec.len = 10))),
           file.path(DIR_MOD, "JMbayes2_priors.txt"))
## what JMbayes2 centred in the survival design (needed to read the baseline on the raw scale)
md <- fit$model_data
writeLines(capture.output(str(md[intersect(c("W_bar", "Wlong_bar", "W_sds", "Wlong_sds"), names(md))])),
           file.path(DIR_MOD, "JMbayes2_centring.txt"))
writeLines(capture.output(print(summary(fit))), file.path(DIR_MOD, "JMbayes2_summary.txt"))

## trace plots for every block, D included (drawn from the chains directly; JMbayes2's own
## traceplot() fails on its stored chains with coda's "Arguments must be mcmc objects")
for (bk in c("alphas", "gammas", "betas1", "sigmas", "D", "bs_gammas")) {
  m <- fit$mcmc[[bk]]; if (is.null(m)) next
  if (!is.list(m) || is.data.frame(m)) m <- list(m)
  ch <- lapply(m, function(x) { x <- as.matrix(unclass(x)); matrix(as.numeric(x), nrow(x), ncol(x), dimnames = list(NULL, colnames(x))) })
  np <- ncol(ch[[1]]); nm <- colnames(ch[[1]]); if (is.null(nm)) nm <- paste0(bk, seq_len(np))
  grDevices::png(file.path(DIR_REP, "figures", paste0("S_trace_JMbayes2_", bk, ".png")),
                 width = 2400, height = 300 + 380 * ceiling(np / 2), res = 150)
  graphics::par(mfrow = c(ceiling(np / 2), 2), mar = c(3, 4, 2, 1))
  for (j in seq_len(np)) {
    y <- sapply(ch, function(x) x[, j])
    graphics::matplot(y, type = "l", lty = 1, col = c("#1f77b4", "#d62728", "#2ca02c")[seq_len(ncol(y))],
                      xlab = "", ylab = "", main = sprintf("%s   (R-hat %.4f)", nm[j],
                        cs$Rhat[match(paste0(bk, ": ", nm[j]), cs$parameter)]))
  }
  grDevices::dev.off()
}

S <- summary(fit)$Survival
r1 <- grep("value", rownames(S)); r2 <- grep("slope", rownames(S))
must(length(r1) == 1 && length(r2) == 1, "association rows found in the JMbayes2 summary")
g <- function(r, m = 1) exp(m * unlist(S[r, c("Mean", "2.5%", "97.5%")]))
HR <- data.frame(Method = "JMbayes2", t(setNames(c(g(r1, 10), g(r2), g("Hal"), g("Dose")),
  c("HR_per10_PANSS", "HR10_low", "HR10_high", "HR_slope", "HRs_low", "HRs_high",
    "HR_haloperidol", "HRh_low", "HRh_high", "HR_dose", "HRd_low", "HRd_high"))))
utils::write.csv(HR, file.path(DIR_MOD, "assoc_JMbayes2.csv"), row.names = FALSE); print(HR)
must(max(cs$Rhat) <= RHAT_MAX, sprintf("every JMbayes2 R-hat is at most %.2f, D included (largest %.4f)", RHAT_MAX, max(cs$Rhat)))
say("==== ", SCRIPT, " finished")
