## ===========================================================================
## 10_exact_core.R  -  the joint model's exact interval-censored likelihood and
## its dynamic-prediction integral, in base R (plus splines). Written for this
## re-analysis; sourced by the fitting (2x) and validation (3x) scripts.
##
## Longitudinal: y_ij = m_i(t_ij) + e_ij, e ~ N(0, sigma^2)
##   m_i(t) = (beta_0 + b_i0) + sum_k (beta_k + b_ik) N_k(t) + bH Hal_i + bD Dose_i
##   N_1..N_3: natural cubic spline, interior knots 1 and 4, boundary 0 and 8
##   b_i ~ N_4(0, D), D unstructured
## Hazard: h_i(t) = h0(t) exp(gH Hal_i + gD Dose_i + a1 m_i(t) + a2 m_i'(t))
##   h0 piecewise constant on (0,1], (1,2], (2,4], (4,6], (6,8]
## Dropout in (L, R]:  S(L | b) - S(R | b);  completer:  S(8 | b)
##
## Integral over b: Gauss-Hermite product rule, centred and scaled at the
## posterior of b given the PANSS history alone (pseudo-adaptive; Rizopoulos
## 2012). Integral of the hazard: 7-point Gauss-Legendre inside each baseline
## piece, so no quadrature interval crosses a jump of h0.
##
## Parameter vector (26): beta (4) | bH, bD | log sigma | chol(D) by column of
## the lower triangle, diagonal on the log scale (10) | gH, gD | a1, a2 |
## log h0 on the five pieces (5).
## ===========================================================================
EX_Q <- 4L
EX_CUTS <- c(0, 1, 2, 4, 6)            # left ends of the baseline pieces
EX_LAB <- c("beta: intercept", "beta: spline 1", "beta: spline 2", "beta: spline 3",
            "beta: haloperidol", "beta: dose (mg)", "log sigma",
            paste0("chol(D)[", c(1, 2, 3, 4, 2, 3, 4, 3, 4, 4), ",", c(1, 1, 1, 1, 2, 2, 2, 3, 3, 4), "]"),
            "gamma: haloperidol", "gamma: dose (mg)", "alpha1: current PANSS", "alpha2: current slope",
            paste0("log h0: weeks ", c("0-1", "1-2", "2-4", "4-6", "6-8")))
EX_NPAR <- length(EX_LAB)

## ---- natural spline basis and its exact derivative ----------------------------
## Same construction as splines::ns (intercept = FALSE); the derivative applies
## the same constraint transformation to the differentiated B-spline basis.
.ex_Ak <- sort(c(rep(BOUND, 4), KNOTS))
.ex_qr <- qr(t(splines::splineDesign(.ex_Ak, BOUND, 4, c(2, 2))[, -1, drop = FALSE]))
ex_N <- function(t, deriv = 0L) {
  B <- splines::splineDesign(.ex_Ak, t, 4, rep(deriv, length(t)), outer.ok = TRUE)[, -1, drop = FALSE]
  t(qr.qty(.ex_qr, t(B)))[, -(1:2), drop = FALSE]
}
ex_X  <- function(t) cbind(1, ex_N(t))          # design of m(t) for beta / b
ex_dX <- function(t) cbind(0, ex_N(t, 1L))      # design of m'(t)

## ---- quadrature rules ------------------------------------------------------------
ex_gh <- function(n) {                           # weight exp(-x^2) (Golub-Welsch)
  if (n == 1) return(list(x = 0, w = sqrt(pi)))
  i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE); o <- order(e$values)
  list(x = e$values[o], w = sqrt(pi) * e$vectors[1, o]^2)
}
ex_gl <- function(n) {                           # on (-1, 1)
  i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- i / sqrt(4 * i^2 - 1)
  e <- eigen(J, symmetric = TRUE); o <- order(e$values)
  list(x = e$values[o], w = 2 * e$vectors[1, o]^2)
}
EX_GL <- ex_gl(7)
## product grid for q dimensions, k nodes each: nodes (K x q) and the log of
## w_k exp(x_k^2) summed over dimensions (the adaptive-rule weight)
ex_grid <- function(k, q = EX_Q) {
  g <- ex_gh(k); I <- as.matrix(expand.grid(rep(list(seq_len(k)), q)))
  list(x = matrix(g$x[I], nrow(I), q), lw = rowSums(matrix(log(g$w[I]) + g$x[I]^2, nrow(I), q)), k = k)
}
## Gauss-Legendre nodes for the integral of the hazard over (0, b], split at the
## baseline cut points; H says which piece each node is in
ex_hquad <- function(b, cuts = EX_CUTS) {
  if (is.na(b) || b <= 0) return(NULL)
  cv <- sort(unique(c(cuts[cuts < b], b))); lo <- head(cv, -1); hi <- cv[-1]
  t <- as.numeric(outer(EX_GL$x, (hi - lo) / 2) + rep((hi + lo) / 2, each = length(EX_GL$x)))
  w <- as.numeric(outer(EX_GL$w, (hi - lo) / 2))
  piece <- findInterval(t, cuts)                  # t strictly inside a piece: no ties at a cut
  H <- matrix(0, length(t), length(cuts)); H[cbind(seq_along(t), piece)] <- 1
  list(w = w, X = ex_X(t), dX = ex_dX(t), H = H)
}

## ---- parameters ---------------------------------------------------------------------
ex_unpack <- function(v) {
  L <- matrix(0, EX_Q, EX_Q); L[lower.tri(L, TRUE)] <- v[8:17]
  diag(L) <- exp(diag(L))
  D <- L %*% t(L)
  list(beta = v[1:4], bcov = v[5:6], sigma = exp(v[7]), D = D, L = L,
       gam = v[18:19], a1 = v[20], a2 = v[21], lh0 = v[22:26])
}
ex_pack <- function(beta, bcov, sigma, D, gam, a1, a2, lh0) {
  L <- t(chol(D)); diag(L) <- log(diag(L))
  c(beta, bcov, log(sigma), L[lower.tri(L, TRUE)], gam, a1, a2, lh0)
}
ex_prep_theta <- function(th) {
  ch <- chol(th$D); th$Dinv <- chol2inv(ch); th$logdetD <- 2 * sum(log(diag(ch))); th
}

## ---- per-patient pieces ----------------------------------------------------------
## data: surv (one row per patient: PatientKey, Hal, Dose, Event, L, R) and long
## (PatientKey, week, PANSS), in the same patient order.
ex_setup <- function(surv, long, horizon = HORIZON) {
  idx <- split(seq_len(nrow(long)), factor(long$PatientKey, levels = surv$PatientKey))
  lapply(seq_len(nrow(surv)), function(i) {
    r <- idx[[i]]; ev <- surv$Event[i] == 1
    list(y = long$PANSS[r], Z = ex_X(long$week[r]), u = c(surv$Hal[i], surv$Dose[i]), ev = ev,
         qA = ex_hquad(if (ev) surv$L[i] else horizon),   # S at L (dropout) or at 8 (completer)
         qB = if (ev) ex_hquad(surv$R[i]) else NULL)      # S at R (dropout)
  })
}
## log S(t | b) for the K nodes (columns of Bb = beta + b)
ex_logS <- function(q, Bb, mu, eta, th) {
  if (is.null(q)) return(rep(0, ncol(Bb)))
  lin <- th$a1 * (q$X %*% Bb + mu) + th$a2 * (q$dX %*% Bb)
  -colSums(q$w * exp(as.numeric(q$H %*% th$lh0) + eta + lin))
}
## nodes for b given the history, and the log of the longitudinal part at each node
ex_nodes <- function(y, Z, mu, th, G) {
  s2 <- th$sigma^2
  A <- crossprod(Z) / s2 + th$Dinv; cA <- chol(A)
  bhat <- backsolve(cA, backsolve(cA, crossprod(Z, y - mu - Z %*% th$beta) / s2, transpose = TRUE))
  Lc <- t(chol(chol2inv(cA)))                     # posterior covariance = Lc Lc'
  B <- as.numeric(bhat) + sqrt(2) * Lc %*% t(G$x)  # 4 x K
  Bb <- B + th$beta
  M <- Z %*% Bb + mu
  ly <- colSums(stats::dnorm(y, M, th$sigma, log = TRUE))
  lb <- -0.5 * (EX_Q * log(2 * pi) + th$logdetD + colSums(B * (th$Dinv %*% B)))
  list(Bb = Bb, lbase = ly + lb + G$lw + 0.5 * EX_Q * log(2) + sum(log(diag(Lc))))
}
.lse <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }
## log-likelihood contributions (one per patient)
ex_loglik_i <- function(v, P, G) {
  th <- ex_prep_theta(ex_unpack(v))
  vapply(P, function(p) {
    mu <- sum(p$u * th$bcov); eta <- sum(p$u * th$gam)
    nd <- ex_nodes(p$y, p$Z, mu, th, G)
    lA <- ex_logS(p$qA, nd$Bb, mu, eta, th)
    ls <- if (p$ev) { lB <- ex_logS(p$qB, nd$Bb, mu, eta, th)
      lA + log(-expm1(pmin(lB - lA, -1e-300))) } else lA
    .lse(nd$lbase + ls)
  }, 0)
}
ex_loglik <- function(v, P, G) { r <- sum(ex_loglik_i(v, P, G)); if (is.finite(r)) r else -1e300 }

## ---- dynamic prediction -------------------------------------------------------------
## pi_i(s) = P(T <= horizon | T > s, history up to s): integral over p(b | history, T > s)
## th: list(beta, bcov, sigma, D, gam, a1, a2, lh0) on the raw PANSS scale; lh0 one
## value per piece of `cuts`.
ex_predict <- function(th, surv, long, s, horizon = HORIZON, k = GH_PRED_PER_DIM, cuts = EX_CUTS) {
  stopifnot(all(long$week <= s))          # only the history up to the landmark may be used
  th <- ex_prep_theta(th); G <- ex_grid(k)
  qS <- ex_hquad(s, cuts); qH <- ex_hquad(horizon, cuts)
  idx <- split(seq_len(nrow(long)), factor(long$PatientKey, levels = surv$PatientKey))
  vapply(seq_len(nrow(surv)), function(i) {
    r <- idx[[i]]; u <- c(surv$Hal[i], surv$Dose[i])
    mu <- sum(u * th$bcov); eta <- sum(u * th$gam)
    nd <- ex_nodes(long$PANSS[r], ex_X(long$week[r]), mu, th, G)
    lS <- ex_logS(qS, nd$Bb, mu, eta, th); lH <- ex_logS(qH, nd$Bb, mu, eta, th)
    lw <- nd$lbase + lS; w <- exp(lw - max(lw)); w <- w / sum(w)
    sum(w * -expm1(lH - lS))
  }, 0)
}

## ---- optimisation helpers ------------------------------------------------------------
## central-difference gradient, optionally on a PSOCK cluster (one column per task)
ex_grad <- function(v, P, G, h = 1e-4 * pmax(1, abs(v)), cl = NULL) {
  force(P); force(G); force(h)            # values, not promises, go to the workers
  f1 <- function(j) { a <- v; b <- v; a[j] <- a[j] + h[j]; b[j] <- b[j] - h[j]
    (ex_loglik(a, P, G) - ex_loglik(b, P, G)) / (2 * h[j]) }
  if (is.null(cl)) vapply(seq_along(v), f1, 0) else unlist(parallel::parLapply(cl, seq_along(v), f1))
}
## numerical Hessian from central differences of the gradient (symmetrised)
ex_hessian <- function(v, P, G, h = 1e-3 * pmax(1, abs(v)), cl = NULL) {
  force(P); force(G); force(h)
  col <- function(j) { a <- v; b <- v; a[j] <- a[j] + h[j]; b[j] <- b[j] - h[j]
    (ex_grad(a, P, G) - ex_grad(b, P, G)) / (2 * h[j]) }
  H <- if (is.null(cl)) sapply(seq_along(v), col) else do.call(cbind, parallel::parLapply(cl, seq_along(v), col))
  (H + t(H)) / 2
}

## ---- fitting --------------------------------------------------------------------------
## Parameter scales for BFGS (roughly the size of one standard error)
EX_PSC <- c(1, 1, 1, 1, 1, 0.1, 0.02, rep(0.05, 10), 0.1, 0.01, 0.002, 0.02, rep(0.1, 5))
## BFGS on -logLik with a parallel central-difference gradient, in resumable chunks
ex_bfgs <- function(v, P, G, cl = NULL, ckpt = NULL, chunk = 50, max_chunks = 40, tol = 1e-6, say = message) {
  st <- if (!is.null(ckpt) && file.exists(ckpt)) readRDS(ckpt) else list(v = v, ll = NA, done = FALSE, it = 0)
  fn <- function(x) -ex_loglik(x, P, G)
  gr <- function(x) -ex_grad(x, P, G, cl = cl)
  ch <- 0
  while (!isTRUE(st$done) && ch < max_chunks) {
    ch <- ch + 1; t0 <- Sys.time()
    o <- stats::optim(st$v, fn, gr, method = "BFGS",
                      control = list(maxit = chunk, reltol = 1e-14, parscale = EX_PSC))
    gain <- if (is.na(st$ll)) NA else -o$value - st$ll
    st <- list(v = o$par, ll = -o$value, it = st$it + o$counts[2],
               done = o$convergence == 0 || (!is.na(gain) && abs(gain) < tol))
    if (!is.null(ckpt)) saveRDS(st, ckpt)
    say(sprintf("    BFGS chunk %d: logLik %.4f  gain %s  [%.1f min]", ch, st$ll,
                if (is.na(gain)) "-" else format(signif(gain, 3)), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  st
}
## Newton-Raphson polish with the numerical Hessian, until max |gradient| < gtol
ex_newton <- function(v, P, G, cl = NULL, gtol = 1e-3, max_it = 8, say = message) {
  for (it in seq_len(max_it)) {
    g <- ex_grad(v, P, G, cl = cl)
    say(sprintf("    Newton %d: logLik %.5f  max|grad| %.2e", it, ex_loglik(v, P, G), max(abs(g))))
    if (max(abs(g)) < gtol) return(list(v = v, g = g, ok = TRUE))
    H <- ex_hessian(v, P, G, cl = cl)
    step <- tryCatch(-solve(H, g), error = function(e) NULL)
    if (is.null(step)) return(list(v = v, g = g, ok = FALSE))
    f0 <- ex_loglik(v, P, G); a <- 1
    while (a > 1e-4 && ex_loglik(v + a * step, P, G) < f0) a <- a / 2
    if (ex_loglik(v + a * step, P, G) < f0) { say("    Newton line search failed; stopping"); break }
    v <- v + a * step
  }
  g <- ex_grad(v, P, G, cl = cl)
  list(v = v, g = g, ok = max(abs(g)) < gtol)
}
## a PSOCK cluster whose workers have CONFIG.R and this file loaded
ex_cluster <- function(n) {
  cl <- parallel::makeCluster(n)
  parallel::clusterCall(cl, function(root) { setwd(root); source("CONFIG.R")
    source(file.path("R", "10_exact_core.R")); NULL }, ROOT)
  cl
}
