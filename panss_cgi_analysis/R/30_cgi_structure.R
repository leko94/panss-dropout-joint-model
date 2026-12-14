## ===========================================================================
## 30_cgi_structure.R  -  time structure of the CGI-Severity mixed model, chosen by
## AIC among pre-specified candidates (plan section 5), all Peuskens patients.
## Random effects are limited to the intercept and at most two time terms.
## Also refits the PANSS model of Paper 6 (no treatment covariates) for reference.
## ===========================================================================
SCRIPT <- "30_cgi_structure"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
suppressPackageStartupMessages({ library(nlme); library(splines) })
d <- read_dev(); lo <- d$long[!is.na(d$long$CGI), ]
lo <- lo[order(lo$PatientKey, lo$week), ]
ctl <- lmeControl(opt = "optim", maxIter = 500, msMaxIter = 500, returnObject = TRUE)
NS2 <- function(t) ns(t, knots = 2, Boundary.knots = BOUND)     # 2-term spline for random effects
cand <- list(
  C1 = list(fixed = CGI ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)), random = ~ 1 | PatientKey,
            label = "spline (knots 1, 4); random intercept"),
  C2 = list(fixed = CGI ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)), random = ~ week | PatientKey,
            label = "spline (knots 1, 4); random intercept + linear"),
  C3 = list(fixed = CGI ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)),
            random = ~ ns(week, knots = 2, Boundary.knots = c(0, 8)) | PatientKey,
            label = "spline (knots 1, 4); random intercept + 2-term spline (knot 2)"),
  C4 = list(fixed = CGI ~ week + I(week^2), random = ~ week | PatientKey, label = "quadratic; random intercept + linear"),
  C5 = list(fixed = CGI ~ week, random = ~ week | PatientKey, label = "linear; random intercept + linear"))
res <- list(); fits <- list()
for (k in names(cand)) {
  f <- try(lme(cand[[k]]$fixed, random = cand[[k]]$random, data = lo, method = "ML", control = ctl), silent = TRUE)
  ok <- !inherits(f, "try-error")
  fits[[k]] <- if (ok) f else NULL
  res[[k]] <- data.frame(Candidate = k, Structure = cand[[k]]$label, Converged = ok,
                         AIC = if (ok) round(AIC(f), 1) else NA, BIC = if (ok) round(BIC(f), 1) else NA,
                         sigma = if (ok) round(f$sigma, 3) else NA)
}
tab <- do.call(rbind, res); print(tab, row.names = FALSE)
best <- tab$Candidate[which.min(ifelse(tab$Converged, tab$AIC, Inf))]
tab$Chosen <- ifelse(tab$Candidate == best, "yes", "")
write_table(tab, "T3a_CGI_structure", caption = "CGI-Severity mixed model: candidate time structures (Peuskens, ML)")
saveRDS(list(choice = best, fixed = cand[[best]]$fixed, random = cand[[best]]$random, label = cand[[best]]$label),
        file.path(DIR_MOD, "cgi_structure.rds"))
say("chosen CGI structure: ", best, " - ", cand[[best]]$label)
pf <- lme(PANSS ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)),
          random = ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) | PatientKey,
          data = d$long[order(d$long$PatientKey, d$long$week), ], method = "ML", control = ctl)
say(sprintf("PANSS model (Paper 6 structure, no treatment terms): AIC %.1f, sigma %.2f", AIC(pf), pf$sigma))
save_session(); say("==== ", SCRIPT, " finished")
