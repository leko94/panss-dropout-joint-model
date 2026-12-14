## ===========================================================================
## joint_core.R  -  fitting the joint models J1-J4 (JMbayes2) and I1/I3 (INLAjoint),
## and reading their posterior means into the plug-in form of pred_core.R.
## ===========================================================================
JM_FORMS <- list(
  J1 = list("PANSS" = ~ value(PANSS) + slope(PANSS)),
  J2 = list("PANSS" = ~ value(PANSS) + slope(PANSS, eps = 2, direction = "back")),
  J3 = list("PANSS" = ~ value(PANSS) + slope(PANSS), "CGI" = ~ value(CGI) + slope(CGI)),
  J4 = list("PANSS" = ~ value(PANSS), "CGI" = ~ value(CGI)))
JM_ASSOC <- list(                          # the same association structures in plug-in form
  J1 = list(list(marker = "PANSS", type = "value"), list(marker = "PANSS", type = "slope")),
  J2 = list(list(marker = "PANSS", type = "value"), list(marker = "PANSS", type = "back", eps = 2)),
  J3 = list(list(marker = "PANSS", type = "value"), list(marker = "PANSS", type = "slope"),
            list(marker = "CGI", type = "value"), list(marker = "CGI", type = "slope")),
  J4 = list(list(marker = "PANSS", type = "value"), list(marker = "CGI", type = "value")))
two_markers <- function(m) m %in% c("J3", "J4", "I3")
CENS_T <- HORIZON + 1e-3
KN_JMB <- c(sqrt(.Machine$double.eps), 1, 2, 4, 6, HORIZON + 2e-3)

prep_fit_data <- function(d, keys = NULL) {
  sv <- d$surv; lo <- d$long
  if (!is.null(keys)) { sv <- sv[sv$PatientKey %in% keys, ]; lo <- lo[lo$PatientKey %in% keys, ] }
  sv$Tfit <- ifelse(sv$Event == 1, sv$T, CENS_T)
  lo <- lo[order(lo$PatientKey, lo$week), ]
  lo$PatientKey <- factor(lo$PatientKey, levels = sv$PatientKey); sv$PatientKey <- factor(sv$PatientKey, levels = levels(lo$PatientKey))
  list(sv = sv, lo = lo)
}

chain_stats <- function(fit) {
  out <- list()
  for (b in names(fit$mcmc)) {
    m <- fit$mcmc[[b]]; if (is.null(m) || !length(m)) next
    if (!is.list(m) || is.data.frame(m)) m <- list(m)
    ml <- coda::mcmc.list(lapply(m, function(x) { x <- as.matrix(unclass(x)); attr(x, "mcpar") <- NULL
      coda::mcmc(matrix(as.numeric(x), nrow(x), ncol(x), dimnames = list(NULL, colnames(x)))) }))
    nm <- colnames(ml[[1]]); if (is.null(nm)) nm <- paste0(b, seq_len(ncol(as.matrix(ml[[1]]))))
    keep <- apply(as.matrix(ml[[1]]), 2, stats::var) > 0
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

fit_jmb <- function(model, fd, n_iter, cgi_struct) {
  ctl <- nlme::lmeControl(opt = "optim", maxIter = 500, msMaxIter = 500)
  lP <- nlme::lme(PANSS ~ splines::ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)),
                  random = ~ splines::ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) | PatientKey,
                  data = fd$lo, method = "ML", control = ctl)
  mixed <- if (two_markers(model)) {
    ## JMbayes2 needs every mixed model fitted to the same data set: rows without a CGI are kept
    lC <- do.call(nlme::lme, list(fixed = cgi_struct$fixed, random = cgi_struct$random, data = fd$lo, method = "ML",
                                  control = ctl, na.action = stats::na.exclude))
    list(lP, lC) } else lP
  sv <- fd$sv
  cx <- survival::coxph(survival::Surv(Tfit, Event) ~ 1, data = sv, x = TRUE)
  JMbayes2::jm(cx, mixed, time_var = "week", functional_forms = JM_FORMS[[model]], Bsplines_degree = 0,
               base_hazard_segments = length(KN_JMB) - 1, knots = list(KN_JMB), n_chains = JMB_CHAINS,
               n_iter = n_iter, n_burnin = round(n_iter * JMB_BURNIN_FRAC), n_thin = JMB_THIN,
               cores = JMB_CHAINS, seed = SEED_MCMC)
}

## posterior means -> plug-in parameters (baseline level still to be matched: lh0 shift)
th_from_jmb <- function(fit, model) {
  M <- fit$statistics$Mean
  Dv <- M$D; nmD <- names(Dv); ij <- regmatches(nmD, gregexpr("[0-9]+", nmD))
  q <- max(as.integer(unlist(ij))); D <- matrix(NA_real_, q, q)
  for (r in seq_along(Dv)) { i <- as.integer(ij[[r]][1]); j <- as.integer(ij[[r]][2]); D[i, j] <- D[j, i] <- Dv[[r]] }
  stopifnot(!any(is.na(D)))
  mk <- list(PANSS = list(beta = unname(M$betas1), sigma = unname(M$sigmas[1]), X = X_P, Z = X_P, re = 1:4))
  if (two_markers(model)) mk$CGI <- list(beta = unname(M$betas2), sigma = unname(M$sigmas[2]), X = X_P, Z = X_C3, re = 5:7)
  stopifnot(length(mk$PANSS$beta) == 4, is.null(mk$CGI) || (length(mk$CGI$beta) == 4 && q == 7))
  as <- JM_ASSOC[[model]]; al <- M$alphas; stopifnot(length(al) == length(as))
  stopifnot(all(mapply(function(a, n) grepl(a$marker, n, fixed = TRUE) &&
                         grepl(if (a$type == "value") "value" else "slope", n, fixed = TRUE), as, names(al))))
  al <- unname(al)
  for (k in seq_along(as)) as[[k]]$alpha <- al[k]
  list(markers = mk, D = D, assoc = as, cuts = c(0, 1, 2, 4, 6), lh0 = unname(M$bs_gammas)[1:5], shift = 0)
}

## Addendum 4: JMbayes2 standardises the association terms, log h(t) = bs_gammas(t) +
## sum_k alpha_k (W_k(t) - Wlong_bar_k), and builds the value of a marker whose fixed-effect
## columns are not all in Z from X centred by Xbar. The log baseline on the scale of the plug-in
## (W = the marker trajectory itself) is therefore bs_gammas - shift, with
## shift = sum_k alpha_k Wlong_bar_k - alpha_value(CGI) * sum(Xbar_CGI * beta_CGI).
shift_parts <- function(fit, model) {
  list(wbar = unlist(lapply(fit$Wlong_bar, as.numeric)),
       xbar = if (two_markers(model)) as.numeric(fit$model_data$Xbar[[2]]) else NULL,
       ival = if (two_markers(model)) grep("value(CGI)", names(fit$statistics$Mean$alphas), fixed = TRUE) else integer(0))
}
shift_from <- function(sp, alphas, beta2 = NULL) {
  stopifnot(length(alphas) == length(sp$wbar))
  sh <- sum(alphas * sp$wbar)
  if (length(sp$ival) && !is.null(beta2)) sh <- sh - alphas[sp$ival] * sum(sp$xbar * beta2)
  unname(sh)
}
analytic_shift <- function(fit, model) {
  sp <- shift_parts(fit, model); M <- fit$statistics$Mean
  shift_from(sp, unname(M$alphas), if (two_markers(model)) unname(M$betas2) else NULL)
}

## JMbayes2 predict(): risk of dropout by week 8 from landmark s, time 8 requested alone
pred_jmb <- function(fit, hist, keys, s, n_samples = JMB_PRED_SAMPLES, model) {
  nd <- data.frame(PatientKey = factor(hist$PatientKey, levels = keys), week = hist$week, PANSS = hist$PANSS, Tfit = s, Event = 0)
  if (two_markers(model)) nd$CGI <- hist$CGI
  r <- predict(fit, newdata = nd, process = "event", times = HORIZON, n_samples = n_samples, seed = SEED_MCMC)
  d <- data.frame(id = as.character(r$id), t = as.numeric(r$times), p = as.numeric(r$pred))
  d <- d[abs(d$t - HORIZON) < 1e-8, ]
  d$p[match(keys, d$id)]
}
## the baseline level of a JMbayes2 fit, matched to its own predict() (one constant per fit)
match_shift <- function(fit, th, model, hist_all, cases) {
  own <- vapply(seq_len(nrow(cases)), function(i) { k <- cases$PatientKey[i]; s <- cases$landmark[i]
    pred_jmb(fit, history_to(hist_all, k, s), k, s, n_samples = 2000L, model = model) }, 0)
  sse <- function(c0) { t2 <- th; t2$lh0 <- th$lh0 - c0
    sum((vapply(seq_len(nrow(cases)), function(i) ex_predict(t2, history_to(hist_all, cases$PatientKey[i], cases$landmark[i]),
                cases$landmark[i], N = 5000L), 0) - own)^2) }
  opt <- stats::optimize(sse, c(-8, 8), tol = 1e-4)
  th$lh0 <- th$lh0 - opt$minimum; th$shift <- opt$minimum
  th$shift_rms <- sqrt(opt$objective / nrow(cases))
  th
}

## marginal DIC, WAIC and LPML of a JMbayes2 fit (stored in the fit, or in its summary)
fit_crit <- function(fit) {
  fs <- fit$fit_stats; if (is.null(fs)) fs <- summary(fit)$fit_stats
  mg <- fs$marginal; g <- function(n) { v <- mg[[n]]; if (is.null(v)) NA_real_ else as.numeric(v)[1] }
  c(DIC = g("DIC"), WAIC = g("WAIC"), LPML = g("LPML"))
}

## plug-in prediction averaged over posterior draws (diagnostic: separates a structural
## difference from the effect of plugging in posterior means)
draws_jmb <- function(fit) {
  blk <- function(b) { m <- fit$mcmc[[b]]; if (is.null(m)) return(NULL); if (!is.list(m) || is.data.frame(m)) m <- list(m)
    do.call(rbind, lapply(m, function(x) { x <- as.matrix(unclass(x)); matrix(as.numeric(x), nrow(x), ncol(x), dimnames = list(NULL, colnames(x))) })) }
  list(betas1 = blk("betas1"), betas2 = blk("betas2"), sigmas = blk("sigmas"), D = blk("D"), alphas = blk("alphas"), bs_gammas = blk("bs_gammas"))
}
ex_predict_avg <- function(th, dr, hist, s, ndraw = 100L, seed = SEED_MCMC) {
  set.seed(seed); idx <- sample.int(nrow(dr$alphas), ndraw)
  mean(vapply(idx, function(i) { t2 <- th
    t2$markers$PANSS$beta <- dr$betas1[i, ]; t2$markers$PANSS$sigma <- dr$sigmas[i, 1]
    if (!is.null(t2$markers$CGI)) { t2$markers$CGI$beta <- dr$betas2[i, ]; t2$markers$CGI$sigma <- dr$sigmas[i, 2] }
    dv <- dr$D[i, ]; ij <- regmatches(colnames(dr$D), gregexpr("[0-9]+", colnames(dr$D))); D <- t2$D
    for (r in seq_along(dv)) { a <- as.integer(ij[[r]][1]); b <- as.integer(ij[[r]][2]); D[a, b] <- D[b, a] <- dv[r] }
    t2$D <- D; for (k in seq_along(t2$assoc)) t2$assoc[[k]]$alpha <- dr$alphas[i, k]
    t2$lh0 <- dr$bs_gammas[i, 1:5] - (if (!is.null(th$shift_parts)) shift_from(th$shift_parts, dr$alphas[i, ], if (!is.null(dr$betas2)) dr$betas2[i, ] else NULL) else th$shift)
    ex_predict(t2, hist, s, N = 4000L, seed = seed + i) }, 0))
}
