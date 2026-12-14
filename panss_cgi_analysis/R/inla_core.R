## ===========================================================================
## inla_core.R  -  INLAjoint fits I1 (PANSS) and I3 (PANSS + CGI, correlated random
## effects), the same structures as J1 and J3, and their posterior means in plug-in form.
## PANSS enters INLAjoint as (PANSS - 90)/10; the plug-in works on that scale too.
## ===========================================================================
INLA_MODELS <- c("I1", "I3")
## PANSS scale used by INLAjoint; defined at top level so that a saved th does not carry the fit with it
PANSS_TF <- local(function(y) (y - 90) / 10, envir = baseenv())
NSP_OBJ <- splines::ns(c(0, 8), knots = c(1, 4), Boundary.knots = c(0, 8))
NSC_OBJ <- splines::ns(c(0, 8), knots = 2, Boundary.knots = c(0, 8))
inla_globals <- function() {        # INLAjoint reads time functions named f1..f20 from the global environment
  g <- globalenv()
  assign("f1", function(x) stats::predict(NSP_OBJ, x)[, 1], envir = g); assign("f2", function(x) stats::predict(NSP_OBJ, x)[, 2], envir = g)
  assign("f3", function(x) stats::predict(NSP_OBJ, x)[, 3], envir = g); assign("f4", function(x) stats::predict(NSC_OBJ, x)[, 1], envir = g)
  assign("f5", function(x) stats::predict(NSC_OBJ, x)[, 2], envir = g)
}
INLA_CUTS <- c(0, 1, 2, 4, 6, HORIZON + 2e-3)
fit_inla <- function(model, fd) {
  inla_globals()
  s2 <- data.frame(num = seq_len(nrow(fd$sv)), Tfit = fd$sv$Tfit, Event = fd$sv$Event)
  l2 <- data.frame(num = match(as.character(fd$lo$PatientKey), as.character(fd$sv$PatientKey)), week = fd$lo$week,
                   PANSS_s = (fd$lo$PANSS - 90) / 10, CGI = fd$lo$CGI)
  fP <- PANSS_s ~ f1(week) + f2(week) + f3(week) + (1 + f1(week) + f2(week) + f3(week) | num)
  fC <- CGI ~ f1(week) + f2(week) + f3(week) + (1 + f4(week) + f5(week) | num)
  two <- model == "I3"
  INLAjoint::joint(formSurv = INLA::inla.surv(time = Tfit, event = Event) ~ 1, formLong = if (two) list(fP, fC) else fP,
                   dataLong = l2, dataSurv = s2, id = "num", timeVar = "week",
                   family = if (two) c("gaussian", "gaussian") else "gaussian", basRisk = "rw1",
                   assoc = if (two) list("CV_CS", "CV_CS") else "CV_CS", cutpoints = INLA_CUTS, corLong = two,
                   control = list(int.strategy = "eb", safemode = FALSE))
}
th_from_inla <- function(fit, model) {
  sm <- summary(fit)
  FE <- sm$FixedEff; if (!is.list(FE) || is.data.frame(FE)) FE <- list(FE)
  getm <- function(tab, pat) { r <- grep(pat, rownames(tab)); stopifnot(length(r) == 1); tab[r, 1] }
  beta_of <- function(tab, L) c(getm(tab, paste0("^Intercept_", L, "$")), getm(tab, paste0("^f1week_", L, "$")),
                                getm(tab, paste0("^f2week_", L, "$")), getm(tab, paste0("^f3week_", L, "$")))
  sd_of <- function(tab) { r <- grep("^Res\\. ?err", rownames(tab)); stopifnot(length(r) == 1)
    if (grepl("variance", rownames(tab)[r])) sqrt(tab[r, 1]) else tab[r, 1] }
  mk <- list(PANSS = list(beta = beta_of(FE[[1]], "L1"), sigma = sd_of(FE[[1]]), X = X_P, Z = X_P, re = 1:4, tf = PANSS_TF))
  key <- c("Intercept_L1", "f1week_L1", "f2week_L1", "f3week_L1")
  if (model == "I3") { mk$CGI <- list(beta = beta_of(FE[[2]], "L2"), sigma = sd_of(FE[[2]]), X = X_P, Z = X_C3, re = 5:7)
    key <- c(key, "Intercept_L2", "f4week_L2", "f5week_L2") }
  RE <- sm$ReffList; if (!is.data.frame(RE)) RE <- RE[[1]]; RE <- as.data.frame(RE); rn <- rownames(RE)
  stopifnot(!any(grepl("SD|corr|Corr", rn)))
  q <- length(key); D <- matrix(NA_real_, q, q)
  for (r in seq_along(rn)) { pr <- strsplit(rn[r], ":", fixed = TRUE)[[1]]
    i <- match(pr[1], key); j <- match(if (length(pr) == 2) pr[2] else pr[1], key)
    if (!is.na(i) && !is.na(j)) D[i, j] <- D[j, i] <- RE[r, 1] }
  stopifnot(!any(is.na(D)))
  AL <- as.data.frame(sm$AssocLS); a <- function(p) AL[grep(p, rownames(AL)), 1]
  as <- list(list(marker = "PANSS", type = "value", alpha = a("^CV_L1")), list(marker = "PANSS", type = "slope", alpha = a("^CS_L1")))
  if (model == "I3") as <- c(as, list(list(marker = "CGI", type = "value", alpha = a("^CV_L2")), list(marker = "CGI", type = "slope", alpha = a("^CS_L2"))))
  stopifnot(all(vapply(as, function(z) length(z$alpha) == 1, TRUE)))
  bn <- grep("baseline", names(fit$summary.random), value = TRUE)[1]
  bh <- fit$summary.random[[bn]]; cuts <- as.numeric(bh$ID); lb <- as.numeric(bh$mean)
  keep <- cuts < HORIZON; cuts <- cuts[keep]; lb <- lb[keep]
  stopifnot(length(cuts) == 5, abs(cuts[1]) < 1e-8)
  SE <- sm$SurvEff; if (!is.list(SE) || is.data.frame(SE)) SE <- list(SE); SE <- as.data.frame(SE[[1]])
  ri <- grep("^Intercept_S1$|^\\(Intercept\\)_S1$", rownames(SE)); intS <- if (length(ri) == 1) SE[ri, 1] else 0
  list(markers = mk, D = D, assoc = as, cuts = cuts, lh0 = lb + intS, shift = 0)
}
