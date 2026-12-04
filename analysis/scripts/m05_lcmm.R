## ===========================================================================
##  m05_lcmm.R  -  joint latent class models (lcmm::Jointlcmm), 1 to G classes.
##
##  Latent class models stall at bad maxima from a single start, so each
##  number of classes gets a grid search: several short runs from random
##  starting values around the one-class fit, then the best one is run to
##  convergence. If the four random effects of the shared-parameter model make
##  the two-class model unfittable, every number of classes falls back to a
##  random intercept and early slope, so BIC still compares like with like.
## ===========================================================================
MODULE <- "m05_lcmm"
.here <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3/scripts" })()
source(file.path(.here, "common.R"))
MODEL <- "Jointlcmm (latent class)"

module_main({
  use_pkg("lcmm")
  D <- get_data(); TR <- D$PEUSKENS
  dd <- TR$long; dd$num <- as.integer(dd$num)
  assign("dd", dd, envir = globalenv())

  SPECS <- list(full = quote(~ ns1 + ns2 + ns3), reduced = quote(~ 1 + ns1))

  ## Build the call with the literal expression random(.lc_m1): lcmm reads the
  ## B argument syntactically, and a pre-computed value would silently give a
  ## deterministic start instead of a random one.
  lc_fit <- function(G, rand, start = NULL, random_start = FALSE, maxiter = 300) {
    cl <- bquote(Jointlcmm(fixed = PANSS ~ ns1 + ns2 + ns3 + Hal + Dose, random = .(rand),
                           subject = "num", ng = .(G), data = dd,
                           survival = Surv(evtime, Dropout) ~ Hal + Dose,
                           hazard = "Weibull", maxiter = .(maxiter)))
    if (G > 1) { cl$mixture <- quote(~ ns1 + ns2 + ns3); cl$classmb <- quote(~ bP + Hal + Dose) }
    if (random_start) cl$B <- quote(random(.lc_m1)) else if (!is.null(start)) cl$B <- start
    eval(cl, envir = globalenv())
  }
  one_class <- function(rand) {
    m <- lc_fit(1, rand)
    if (m$conv != 1) { say("  one-class fit conv=", m$conv, "; continuing from where it stopped")
      m <- lc_fit(1, rand, start = m$best) }
    m }
  grid_fit <- function(G, rand, m1) {
    assign(".lc_m1", m1, envir = globalenv())
    best <- NULL
    for (k in seq_len(P$lc_rep)) {
      set.seed(SEED + 100 * G + k)
      t0 <- Sys.time()
      f <- try(lc_fit(G, rand, random_start = TRUE, maxiter = 30), silent = TRUE)
      say(sprintf("    %d classes, start %d of %d: %s  [%.1f min]", G, k, P$lc_rep,
                  if (inherits(f, "try-error")) "failed" else sprintf("logLik %.2f", f$loglik),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
      if (inherits(f, "try-error") || !is.finite(f$loglik)) next
      if (is.null(best) || f$loglik > best$loglik) best <- f }
    if (is.null(best)) return(NULL)
    say("    ", G, " classes: running the best start to convergence")
    f <- lc_fit(G, rand, start = best$best, maxiter = 300)
    if (f$conv == 2) f <- lc_fit(G, rand, start = f$best, maxiter = 300)
    say(sprintf("  %d classes: logLik %.2f  conv %d  BIC %.1f", G, f$loglik, f$conv, f$BIC))
    f }

  ## choose the random-effects structure on the two-class model
  spec <- step("random-effects structure for the latent class models", {
    chosen <- NULL
    for (sp in names(SPECS)) {
      m1 <- cached(paste0("lcmm_", EVTIME_MODE, "_", PROFILE, "_", sp, "_G1"), one_class(SPECS[[sp]]))
      if (is.null(m1) || m1$conv != 1) { say("  ", sp, ": one-class model did not converge"); next }
      m2 <- cached(paste0("lcmm_", EVTIME_MODE, "_", PROFILE, "_", sp, "_G2"), grid_fit(2, SPECS[[sp]], m1))
      if (!is.null(m2) && m2$conv == 1) { chosen <- sp; break }
      say("  ", sp, ": two-class model did not converge, trying the next structure") }
    if (is.null(chosen)) stop("no random-effects structure gave a converged two-class model")
    say("  using random effects '", chosen, "': ", deparse(SPECS[[chosen]])); chosen })
  if (is.null(spec)) stop("latent class models could not be fitted")

  fits <- list()
  fits[["1"]] <- load_fit(paste0("lcmm_", EVTIME_MODE, "_", PROFILE, "_", spec, "_G1"))
  fits[["2"]] <- load_fit(paste0("lcmm_", EVTIME_MODE, "_", PROFILE, "_", spec, "_G2"))
  if (P$lc_g >= 3) for (G in 3:P$lc_g)
    fits[[as.character(G)]] <- cached(paste0("lcmm_", EVTIME_MODE, "_", PROFILE, "_", spec, "_G", G),
                                      grid_fit(G, SPECS[[spec]], fits[["1"]]))
  fits <- fits[!vapply(fits, is.null, TRUE)]

  best <- step("choose the number of classes", {
    tb <- do.call(rbind, lapply(names(fits), function(g) { f <- fits[[g]]
      cls <- if (!is.null(f$pprob)) round(100 * prop.table(table(factor(f$pprob$class, levels = seq_len(as.integer(g))))), 1) else NA
      data.frame(Model = MODEL, classes = as.integer(g), random_effects = spec, conv = f$conv,
                 logLik = f$loglik, npar = length(f$best), AIC = f$AIC, BIC = f$BIC,
                 class_sizes_pct = paste(cls, collapse = "/")) }))
    wcsv(tb, "lcmm_class_selection")
    ok <- tb[tb$conv == 1, ]
    g <- as.character(ok$classes[which.min(ok$BIC)])
    say("  BIC chooses ", g, " classes")
    fits[[g]] })
  if (is.null(best)) stop("no converged latent class model")

  step("parameter table", {
    se <- tryCatch(sqrt(pmax(0, diag(as.matrix(stats::vcov(best))))), error = function(e) {
      say("  no variance matrix: ", conditionMessage(e)); NULL })
    nm <- names(best$best)
    v <- as.numeric(best$best)
    if (is.null(se) || length(se) != length(v)) se <- rep(NA_real_, length(v))
    wcsv(do.call(rbind, lapply(seq_along(v), function(j)
      param_row(MODEL, nm[j], v[j], se[j], v[j] - 1.96 * se[j], v[j] + 1.96 * se[j],
                note = paste0(best$ng, " classes, random effects ", spec)))), "params_lcmm")
    wcsv(data.frame(Model = paste0(MODEL, ", ", best$ng, " classes"), logLik = best$loglik,
                    npar = length(best$best), AIC = best$AIC, BIC = best$BIC,
                    logLik_longitudinal = NA, logLik_dropout_given_PANSS = NA,
                    event_time = "midpoint",
                    note = paste("random effects", spec)), "fit_lcmm")
    NULL })

  step("dynamic predictions", {
    if (!best$conv %in% 1:3) stop("dynpred needs a converged model")
    predict_all(MODEL, function(dat, s, at, hist) {
      nd <- hist; nd$num <- match(as.character(nd$PatientID), as.character(at$PatientID))
      nd$evtime <- max(s, 1e-3); nd$Dropout <- 0     # nothing after the landmark may reach the prediction
      r <- dynpred(best, newdata = nd, event = 1, landmark = s, horizon = HORIZON - s,
                   var.time = "week", draws = FALSE)
      pp <- r$pred
      as.numeric(pp$pred[match(seq_len(nrow(at)), pp$num)]) })
    NULL })
})
