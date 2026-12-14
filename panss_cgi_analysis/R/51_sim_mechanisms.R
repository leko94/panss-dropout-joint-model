## ===========================================================================
## 51_sim_mechanisms.R  -  Addendum 5, part 4 (synthetic data only; runs anywhere).
## How a background (symptom-unrelated) share of dropout, heavy-tailed random effects and
## sudden deteriorations cap the discrimination of dynamic predictions, while the
## association between the trajectory and dropout stays clearly significant.
##   trajectories: PANSS from the fitted J1 parameters (fixed effects, D, sigma);
##   hazard: h(t) = h_bg + exp(lh0(t) + log k + a_v m(t) + a_s m'(t))  (J1 associations);
##   scenarios: background share 0, 1/3, 2/3  x  normal / multivariate-t(3) random effects
##              x  no shocks / 10% of patients with a sudden 15-30 point worsening over 1 week;
##   h_bg and k are solved so that 28% leave by week 8 with the target background share.
## Per replicate: a training and a validation trial of 1,362 patients each.
##   association: grouped proportional-hazards fit (PANSS level and change) on the training trial;
##   discrimination / calibration at weeks 2 and 4 on the validation trial of:
##     oracle  = the true risk given the true random effects and shock;
##     JM      = the joint-model prediction with the TRUE hazard and parameters but a Gaussian
##               posterior for the random effects given the observed visits (best case of a JM);
##     LM      = landmark logistic model (PANSS level + change) fitted on the training trial.
## ===========================================================================
args <- commandArgs(trailingOnly = TRUE)
TH_FILE <- if (length(args) >= 1) args[1] else file.path("03_models", "th_J1_full.rds")
OUT <- if (length(args) >= 2) args[2] else file.path("06_report")
R_REPS <- if (length(args) >= 3) as.integer(args[3]) else 50L
source(file.path("R", "pred_core.R")); source(file.path("R", "validation_core.R"))
HORIZON <- 8; SEED_MCMC <- 3028
suppressPackageStartupMessages(library(parallel))
th <- readRDS(TH_FILE); mk <- th$markers$PANSS; D <- th$D
a_v <- th$assoc[[1]]$alpha; a_s <- th$assoc[[2]]$alpha
VIS <- c(0, 1, 2, 4, 6); N <- 1362L; DT <- 0.02; TG <- seq(0, 8, by = DT)
XG <- X_P(TG); dXG <- (X_P(TG + 1e-4) - X_P(TG - 1e-4)) / 2e-4
lh0g <- th$lh0[findInterval(TG, th$cuts)]
draw_b <- function(n, re) { z <- matrix(stats::rnorm(n * 4), n) %*% chol(D)
  if (re == "t3") { w <- sqrt(stats::rchisq(n, 3) / 3); z <- z * sqrt(1 / 3) / w }       # t(3) with covariance D
  z }
draw_patients <- function(n, re, shock) {
  b <- draw_b(n, re); m <- matrix(as.numeric(XG %*% mk$beta), n, length(TG), byrow = TRUE) + b %*% t(XG)
  dm <- matrix(as.numeric(dXG %*% mk$beta), n, length(TG), byrow = TRUE) + b %*% t(dXG)
  J <- rep(0, n); tau <- rep(Inf, n)
  if (shock) { s <- stats::runif(n) < 0.10; J[s] <- stats::runif(sum(s), 15, 30); tau[s] <- stats::runif(sum(s), 0.5, 7.5)
    u <- outer(-tau, TG, "+"); ramp <- pmin(pmax(u, 0), 1); m <- m + J * ramp; dm <- dm + J * (u >= 0 & u < 1) }
  list(b = b, J = J, tau = tau, m = m, dm = dm, n = n) }
sym_haz <- function(P, logk) exp(matrix(lh0g, P$n, length(TG), byrow = TRUE) + logk + a_v * P$m + a_s * P$dm)
cumint <- function(h) t(apply(h, 1, function(x) c(0, cumsum((x[-1] + x[-length(x)]) / 2 * DT))))
## solve h_bg and k for a 28% dropout and a target background share, on a pilot sample
solve_hazard <- function(re, shock, share_bg, seed) { set.seed(seed); P <- draw_patients(4000, re, shock)
  f <- function(par) { hb <- if (share_bg == 0) 0 else exp(par[1]); logk <- par[2]
    hs <- sym_haz(P, logk); Hs <- cumint(hs); H <- Hs + hb * matrix(TG, P$n, length(TG), byrow = TRUE)
    S <- exp(-H); p8 <- 1 - S[, ncol(S)]
    bgshare <- if (hb == 0) 0 else mean(rowSums(hb * S) * DT) / mean(p8)
    (mean(p8) - 0.28)^2 * 100 + (bgshare - share_bg)^2 * 10 }
  o <- stats::optim(c(log(0.02), 0), f, method = "Nelder-Mead", control = list(reltol = 1e-12, maxit = 4000))
  c(hb = if (share_bg == 0) 0 else exp(o$par[1]), logk = o$par[2]) }
## one simulated trial: event times, observed visits, intervals
simulate_trial <- function(re, shock, pars) { P <- draw_patients(N, re, shock)
  hs <- sym_haz(P, pars[["logk"]]); H <- cumint(hs) + pars[["hb"]] * matrix(TG, N, length(TG), byrow = TRUE)
  u <- -log(stats::runif(N)); Tev <- vapply(seq_len(N), function(i) { j <- which(H[i, ] >= u[i])[1]; if (is.na(j)) Inf else TG[j] }, 0)
  long <- do.call(rbind, lapply(seq_len(N), function(i) { v <- VIS[VIS < Tev[i]]; if (!length(v)) return(NULL)
    data.frame(id = i, week = v, PANSS = P$m[i, match(v, round(TG, 2))] + stats::rnorm(length(v), 0, mk$sigma)) }))
  list(P = P, H = H, Tev = Tev, long = long) }
lm_set <- function(tr, s) { at <- which(tr$Tev > s); L <- tr$long
  cur <- L[L$week == s, ]; prv <- L[L$week == VIS[match(s, VIS) - 1], ]
  d <- data.frame(id = at, y = as.integer(tr$Tev[at] <= 8))
  d$P <- cur$PANSS[match(d$id, cur$id)]; d$dP <- d$P - prv$PANSS[match(d$id, prv$id)]
  d$oracle <- 1 - exp(-(tr$H[at, ncol(tr$H)] - tr$H[at, round(s / DT) + 1])); d }
## joint-model prediction with the true hazard (background + symptom part) and a Gaussian posterior
jm_predict <- function(hist, s, pars, Nd = 2000L, seed = 1) {
  th2 <- th; th2$lh0 <- th$lh0 + pars[["logk"]]
  pb <- post_b(th2, hist); set.seed(seed)
  b <- matrix(stats::rnorm(Nd * 4), Nd) %*% chol(pb$V) + matrix(pb$mean, Nd, 4, byrow = TRUE)
  Hs <- cumhaz(th2, b, 0, s) + pars[["hb"]] * s; Ht <- Hs + cumhaz(th2, b, s, 8) + pars[["hb"]] * (8 - s)
  sum(exp(-Hs) - exp(-Ht)) / sum(exp(-Hs)) }
cal2 <- function(y, p) { lp <- stats::qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
  c(citl = unname(stats::coef(stats::glm(y ~ offset(lp), family = stats::binomial))[1]),
    slope = unname(stats::coef(stats::glm(y ~ lp, family = stats::binomial))[2])) }
one_rep <- function(r, sc, pars) { set.seed(5100 + 1000 * sc$id + r)
  trn <- simulate_trial(sc$re, sc$shock, pars); val <- simulate_trial(sc$re, sc$shock, pars)
  ## association on the training trial (grouped PH, intervals weeks 1-6)
  iv <- do.call(rbind, lapply(2:5, function(k) { s <- VIS[k]; d <- lm_set(trn, s); nx <- c(1, 2, 4, 6, 8)[k]
    d$event <- as.integer(trn$Tev[d$id] <= nx); d$k <- k; d }))
  g <- stats::glm(event ~ 0 + factor(k) + I((P - 80) / 10) + I(dP / 10), family = stats::binomial(link = "cloglog"), data = iv)
  g0 <- stats::glm(event ~ 0 + factor(k), family = stats::binomial(link = "cloglog"), data = iv)
  cs <- summary(g)$coefficients; pv <- cs[nrow(cs), 4]; hr <- exp(cs[nrow(cs), 1]); hrl <- exp(cs[nrow(cs) - 1, 1])
  plr <- stats::pchisq(2 * (as.numeric(stats::logLik(g)) - as.numeric(stats::logLik(g0))), df = 2, lower.tail = FALSE)
  out <- data.frame(rep = r, landmark = NA, measure = c("HR_change_per10", "HR_level_per10", "p_change", "p_trajectory"), value = c(hr, hrl, pv, plr))
  for (s in c(2, 4)) { dt <- lm_set(trn, s); dv <- lm_set(val, s)
    f <- stats::glm(y ~ P + dP, family = stats::binomial, data = dt); dv$LM <- stats::predict(f, dv, type = "response")
    sub <- dv[sample(nrow(dv), min(300, nrow(dv))), ]
    sub$JM <- vapply(seq_len(nrow(sub)), function(i) { h <- val$long[val$long$id == sub$id[i] & val$long$week <= s, ]
      jm_predict(h, s, pars, seed = i) }, 0)
    for (v in c("oracle", "LM")) { a <- auc_delong(dv[[v]], dv$y)[["AUC"]]; cl <- cal2(dv$y, dv[[v]])
      out <- rbind(out, data.frame(rep = r, landmark = s, measure = paste0(c("AUC_", "CITL_", "slope_"), v), value = c(a, cl))) }
    for (v in c("oracle", "JM")) { a <- auc_delong(sub[[v]], sub$y)[["AUC"]]; cl <- cal2(sub$y, sub[[v]])
      out <- rbind(out, data.frame(rep = r, landmark = s, measure = paste0(c("AUCsub_", "CITLsub_", "slopesub_"), v), value = c(a, cl))) }
    top <- sub$id %in% which(val$P$J > 0)
    if (any(top)) out <- rbind(out, data.frame(rep = r, landmark = s, measure = c("shocked_observed", "shocked_JM", "shocked_oracle"),
                                                 value = c(mean(sub$y[top]), mean(sub$JM[top]), mean(sub$oracle[top])))) }
  out }
SC <- expand.grid(share_bg = c(0, 1/3, 2/3), re = c("normal", "t3"), shock = c(FALSE, TRUE), stringsAsFactors = FALSE); SC$id <- seq_len(nrow(SC))
RES <- list(); PARS <- list()
for (i in seq_len(nrow(SC))) { sc <- SC[i, ]; t0 <- Sys.time()
  pars <- solve_hazard(sc$re, sc$shock, sc$share_bg, seed = 900 + i); PARS[[i]] <- cbind(sc, t(pars))
  rr <- parallel::mclapply(seq_len(R_REPS), one_rep, sc = sc, pars = pars, mc.cores = if (.Platform$OS.type == "windows") 1L else 2L)
  rr <- do.call(rbind, rr[vapply(rr, is.data.frame, TRUE)])
  RES[[i]] <- cbind(sc[rep(1, nrow(rr)), c("share_bg", "re", "shock")], rr)
  cat(sprintf("scenario %d/%d (bg %.2f, %s, shock %s): %d reps in %.1f min\n", i, nrow(SC), sc$share_bg, sc$re, sc$shock,
              length(unique(rr$rep)), as.numeric(difftime(Sys.time(), t0, units = "mins")))) }
RES <- do.call(rbind, RES); PARS <- do.call(rbind, PARS)
dir.create(file.path(OUT, "tables"), recursive = TRUE, showWarnings = FALSE); dir.create(file.path(OUT, "figures"), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(RES, file.path(OUT, "tables", "sim_mechanisms_raw.csv"), row.names = FALSE)
utils::write.csv(PARS, file.path(OUT, "tables", "sim_mechanisms_hazard_parameters.csv"), row.names = FALSE)
## summary
agg <- stats::aggregate(value ~ share_bg + re + shock + landmark + measure, data = RES[!is.na(RES$landmark), ], FUN = mean)
assoc <- RES[is.na(RES$landmark), ]
pw <- stats::aggregate(value ~ share_bg + re + shock, data = assoc[assoc$measure == "p_trajectory", ], FUN = function(p) mean(p < 0.05))
mlp <- stats::aggregate(value ~ share_bg + re + shock, data = assoc[assoc$measure == "p_trajectory", ], FUN = function(p) stats::median(-log10(p)))
hrc <- stats::aggregate(value ~ share_bg + re + shock, data = assoc[assoc$measure == "HR_change_per10", ], FUN = stats::median)
wide <- function(lm) { x <- agg[agg$landmark == lm, ]; w <- stats::reshape(x[, c("share_bg", "re", "shock", "measure", "value")],
  idvar = c("share_bg", "re", "shock"), timevar = "measure", direction = "wide"); names(w) <- sub("value.", "", names(w)); w$landmark <- lm; w }
SUM <- rbind(wide(2), wide(4))
SUM <- merge(SUM, setNames(pw, c("share_bg", "re", "shock", "power_trajectory")), by = c("share_bg", "re", "shock"))
SUM <- merge(SUM, setNames(mlp, c("share_bg", "re", "shock", "median_minus_log10_p")), by = c("share_bg", "re", "shock"))
SUM <- merge(SUM, setNames(hrc, c("share_bg", "re", "shock", "HR_change_median")), by = c("share_bg", "re", "shock"))
SUM <- SUM[order(SUM$landmark, SUM$shock, SUM$re, SUM$share_bg), ]
num <- vapply(SUM, is.numeric, TRUE); SUM[num] <- lapply(SUM[num], round, 3)
utils::write.csv(SUM, file.path(OUT, "tables", "T7g_simulation_summary.csv"), row.names = FALSE)
print(SUM, row.names = FALSE)
## figure: AUC of oracle / JM / LM against the background share, by scenario (week 4)
grDevices::png(file.path(OUT, "figures", "F7c_simulation_AUC.png"), width = 2200, height = 1100, res = 200)
graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1))
for (sh in c(FALSE, TRUE)) { x <- SUM[SUM$landmark == 4 & SUM$shock == sh, ]
  graphics::plot(NA, xlim = c(0, 2/3), ylim = c(0.5, 0.85), xlab = "Share of dropout unrelated to symptoms", ylab = "AUC at week 4 (validation trial)",
                 main = if (sh) "10% sudden deteriorations" else "No sudden deteriorations", xaxt = "n")
  graphics::axis(1, at = c(0, 1/3, 2/3), labels = c("0", "1/3", "2/3")); graphics::abline(h = 0.5, lty = 3)
  cols <- c(oracle = "black", JM = "#2ca02c", LM = "#d62728")
  for (re in c("normal", "t3")) { y <- x[x$re == re, ]; lt <- if (re == "normal") 1 else 2
    graphics::lines(y$share_bg, y$AUC_oracle, col = cols["oracle"], lty = lt, lwd = 2, type = "b", pch = 16)
    graphics::lines(y$share_bg, y$AUCsub_JM, col = cols["JM"], lty = lt, lwd = 2, type = "b", pch = 16)
    graphics::lines(y$share_bg, y$AUC_LM, col = cols["LM"], lty = lt, lwd = 2, type = "b", pch = 16) }
  if (!sh) graphics::legend("topright", c("true risk (oracle)", "joint model, true parameters", "landmark model", "normal random effects", "t(3) random effects"),
                            col = c(cols, "grey40", "grey40"), lty = c(1, 1, 1, 1, 2), lwd = 2, bty = "n", cex = 0.75) }
grDevices::dev.off()
cat("done\n")
