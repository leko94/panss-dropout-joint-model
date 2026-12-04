## ===========================================================================
##  exactml_core.R  -  the exact interval-censored joint model, in base R.
##
##  longitudinal  PANSS_ij = X(t_ij)'beta + u_i'bcov + Z(t_ij)'b_i + e_ij
##                X = Z = [1, ns(t; knots 1,4; boundary 0,8)]  -> b_i is 4-dim
##                e ~ N(0, sigma^2), b ~ N(0, D)
##  hazard        h_i(t) = h0(t) exp(u_i'gam + a1 m_i(t) + a2 m_i'(t))
##                h0 piecewise constant on the visit grid 0,1,2,4,6,8
##  dropout       known only to lie in (L, R]: contributes S(L|b) - S(R|b)
##  completers    contribute S(8|b)
##
##  The integral over b is adaptive Gauss-Hermite: deterministic, no Monte
##  Carlo error. The cumulative hazard is integrated piece by piece, so the
##  jumps of the piecewise baseline fall between quadrature pieces, never inside.
##  No packages beyond splines.
## ===========================================================================

gauss_hermite <- function(n) {          # weight exp(-x^2), Golub-Welsch
  if (n == 1) return(list(nodes = 0, weights = sqrt(pi)))
  i <- seq_len(n - 1); J <- matrix(0, n, n)
  J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE); o <- order(e$values)
  list(nodes = e$values[o], weights = sqrt(pi) * e$vectors[1, o]^2)
}
gauss_legendre <- function(n) {         # on (-1, 1)
  i <- seq_len(n - 1); J <- matrix(0, n, n)
  J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- i / sqrt(4 * i^2 - 1)
  e <- eigen(J, symmetric = TRUE); o <- order(e$values)
  list(nodes = e$values[o], weights = 2 * e$vectors[1, o]^2)
}
EM_Q <- 4; EM_GL <- gauss_legendre(7); EM_LOG2PI <- log(2 * pi)

em_grid <- local({ cache <- list()
  function(k, q = EM_Q) { key <- paste(k, q)
    if (is.null(cache[[key]])) {
      gh <- gauss_hermite(k)
      g <- as.matrix(do.call(expand.grid, rep(list(seq_len(k)), q)))
      nodes <- matrix(gh$nodes[g], nrow(g), q)
      adj <- rowSums(nodes^2) + rowSums(matrix(log(gh$weights)[g], nrow(g), q))
      cache[[key]] <<- list(g = nodes, adj = adj) }
    cache[[key]] } })

em_X  <- function(t) cbind(1, matrix(ns(t, knots = c(1, 4), Boundary.knots = c(0, 8)), length(t)))
em_dX <- function(t) { h <- 1e-5
  cbind(0, matrix((ns(t + h, knots = c(1, 4), Boundary.knots = c(0, 8)) -
                   ns(t - h, knots = c(1, 4), Boundary.knots = c(0, 8))) / (2 * h), length(t))) }
em_H  <- function(t) {                   # piecewise-constant baseline indicator
  k <- findInterval(t, c(0, 1, 2, 4, 6), left.open = TRUE)
  k <- pmin(pmax(k, 1), 5)
  m <- matrix(0, length(t), 5); m[cbind(seq_along(t), k)] <- 1; m }
## quadrature for the integral over (0, b], split at the breakpoints
em_quad <- function(b) {
  if (is.na(b) || b <= 1e-12) return(NULL)
  cuts <- sort(unique(c(0, c(1, 2, 4, 6)[c(1, 2, 4, 6) < b], b)))
  lo <- head(cuts, -1); hi <- cuts[-1]
  t <- as.numeric(outer(EM_GL$nodes, (hi - lo) / 2) + rep((hi + lo) / 2, each = length(EM_GL$nodes)))
  w <- as.numeric(outer(EM_GL$weights, (hi - lo) / 2))
  list(w = w, X = em_X(t), dX = em_dX(t), H = em_H(t))
}

## precompute everything that does not depend on the parameters
em_setup <- function(dat, k = 3) {
  sv <- dat$surv; lo <- dat$long
  sp <- split(seq_len(nrow(lo)), factor(as.character(lo$PatientID), levels = as.character(sv$PatientID)))
  pre <- lapply(seq_len(nrow(sv)), function(i) {
    r <- sp[[i]]
    list(y = lo$PANSS[r], Z = em_X(lo$week[r]), u = c(sv$Hal[i], sv$Dose[i]), di = sv$Dropout[i],
         qL = if (sv$Dropout[i] == 1) em_quad(sv$IntStart[i]) else NULL,
         qR = if (sv$Dropout[i] == 1) em_quad(sv$IntEnd[i])   else NULL,
         qC = if (sv$Dropout[i] == 0) em_quad(sv$FinalWeek[i]) else NULL) })
  list(pre = pre, k = k, grid = em_grid(k), n = nrow(sv))
}

em_unpack <- function(v) {
  i <- 0; g <- function(n) { o <- v[i + seq_len(n)]; i <<- i + n; o }
  beta <- g(4); bcov <- g(2); sigma <- exp(g(1))
  L <- matrix(0, EM_Q, EM_Q); L[lower.tri(L, TRUE)] <- g(EM_Q * (EM_Q + 1) / 2)
  diag(L) <- exp(pmax(pmin(diag(L), 8), -8)); Dm <- L %*% t(L)
  gam <- g(2); al <- g(2); bsg <- g(5)
  list(beta = beta, bcov = bcov, sigma = sigma, Dm = Dm, Dinv = chol2inv(chol(Dm)),
       Dld = 2 * sum(log(diag(L))), gam = gam, a1 = al[1], a2 = al[2], bsg = bsg)
}
EM_NPAR <- 4 + 2 + 1 + 10 + 2 + 2 + 5
EM_LABELS <- c("Intercept", "Spline 1", "Spline 2", "Spline 3",
  "Haloperidol (trajectory)", "Dose, mg (trajectory)", "log sigma",
  paste0("chol(D)", seq_len(10)), "Haloperidol (hazard)", "Dose, mg (hazard)",
  "alpha1, current PANSS", "alpha2, current slope",
  paste("log baseline hazard, weeks", c("0-1", "1-2", "2-4", "4-6", "6-8")))

em_lS <- function(q, Bb, mu, eta, th) {   # log S over the nodes
  if (is.null(q)) return(0)
  lh <- as.numeric(q$H %*% th$bsg) + eta
  -colSums(q$w * exp(lh + th$a1 * (q$X %*% Bb + mu) + th$a2 * (q$dX %*% Bb)))
}

## the node set for one subject's longitudinal history
em_nodes <- function(y, Z, mu, th, G) {
  s2 <- th$sigma^2
  res <- y - mu - as.numeric(Z %*% th$beta)
  A <- crossprod(Z) / s2 + th$Dinv; ch <- chol(A)
  b0 <- backsolve(ch, backsolve(ch, crossprod(Z, res) / s2, transpose = TRUE))
  Lc <- t(chol(chol2inv(ch)))
  B <- sweep(sqrt(2) * (G$g %*% t(Lc)), 2, as.numeric(b0), "+")
  Bb <- t(B) + th$beta
  MU <- Z %*% Bb + mu
  ly <- colSums(matrix(stats::dnorm(y, MU, th$sigma, log = TRUE), length(y), ncol(MU)))
  lp <- -0.5 * (EM_Q * EM_LOG2PI + th$Dld + colSums(t(B) * (th$Dinv %*% t(B))))
  list(Bb = Bb, base = ly + lp + G$adj + (EM_Q / 2) * log(2) + sum(log(diag(Lc))))
}

em_loglik <- function(v, EM, vec = FALSE) {
  th <- em_unpack(v); out <- numeric(EM$n)
  for (i in seq_along(EM$pre)) {
    p <- EM$pre[[i]]; mu <- sum(p$u * th$bcov); eta <- sum(p$u * th$gam)
    nd <- em_nodes(p$y, p$Z, mu, th, EM$grid)
    ls <- if (p$di == 1) {
      lL <- em_lS(p$qL, nd$Bb, mu, eta, th); lR <- em_lS(p$qR, nd$Bb, mu, eta, th)
      lL + log1p(-pmin(exp(lR - lL), 1 - 1e-14))
    } else em_lS(p$qC, nd$Bb, mu, eta, th)
    lv <- nd$base + ls; mx <- max(lv); out[i] <- log(sum(exp(lv - mx))) + mx
  }
  if (vec) out else sum(out)
}

## starting values from a longitudinal mixed model and a crude hazard
em_start <- function(EM, lme_fit = NULL) {
  if (!is.null(lme_fit)) {
    fx <- nlme::fixef(lme_fit); Dm <- as.matrix(nlme::getVarCov(lme_fit)); sg <- lme_fit$sigma
    beta <- as.numeric(fx[1:4]); bcov <- as.numeric(fx[5:6])
  } else {
    y <- unlist(lapply(EM$pre, `[[`, "y")); Z <- do.call(rbind, lapply(EM$pre, `[[`, "Z"))
    U <- do.call(rbind, lapply(EM$pre, function(p) matrix(p$u, nrow(p$Z), 2, byrow = TRUE)))
    cf <- qr.solve(cbind(Z, U), y); beta <- cf[1:4]; bcov <- cf[5:6]
    sg <- 8; Dm <- diag(c(250, 250, 800, 250))
  }
  L <- t(chol(Dm)); dl <- diag(L); diag(L) <- log(dl)
  ev <- sum(vapply(EM$pre, `[[`, 0, "di")) / EM$n
  c(beta, bcov, log(sg), L[lower.tri(L, TRUE)], 0, 0, 0.01, 0.05, rep(log(-log(1 - ev) / 8), 5))
}

## optimisation in resumable chunks; parameters are scaled by roughly their
## standard errors, or BFGS's line search fails on the first step
EM_PSC <- c(rep(1, 4), 0.1, 0.01, 0.01, rep(0.1, 10), 0.1, 0.01, 0.003, 0.02, rep(0.15, 5))
em_fit <- function(EM, v0, checkpoint = NULL, chunk = 25, max_chunks = 20, say = message) {
  st <- if (!is.null(checkpoint) && file.exists(checkpoint)) readRDS(checkpoint) else list(v = v0, ll = NA, conv = NA, it = 0)
  f <- function(x) { r <- -em_loglik(x, EM); if (is.finite(r)) r else 1e12 }
  for (ch in seq_len(max_chunks)) {
    if (isTRUE(st$conv == 0)) break
    t0 <- Sys.time()
    o <- stats::optim(st$v, f, method = "BFGS", control = list(maxit = chunk, reltol = 1e-11, parscale = EM_PSC))
    gain <- if (is.na(st$ll)) NA else -o$value - st$ll
    st <- list(v = o$par, ll = -o$value, conv = o$convergence, it = st$it + o$counts[1])
    if (!is.null(checkpoint)) saveRDS(st, checkpoint)
    say(sprintf("    chunk %2d: logLik %.3f  gain %s  conv %d  [%.1f min]", ch, st$ll,
                if (is.na(gain)) "-" else sprintf("%.3f", gain), o$convergence,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    if (!is.na(gain) && abs(gain) < 1e-3) { st$conv <- 0; if (!is.null(checkpoint)) saveRDS(st, checkpoint); break }
  }
  st
}

## standard errors: inverse of the numerical observed information, plus the
## outer-product-of-scores (BHHH) version as a check
em_se <- function(EM, v, hessian = TRUE) {
  np <- length(v); h <- pmax(abs(v) * 1e-4, 1e-6)
  S <- matrix(NA_real_, EM$n, np); g <- numeric(np)
  for (j in seq_len(np)) { vp <- v; vm <- v; vp[j] <- v[j] + h[j]; vm[j] <- v[j] - h[j]
    a <- em_loglik(vp, EM, TRUE); b <- em_loglik(vm, EM, TRUE)
    S[, j] <- (a - b) / (2 * h[j]); g[j] <- sum(S[, j]) }
  V_bhhh <- tryCatch(chol2inv(chol(crossprod(S))), error = function(e) MASS_ginv(crossprod(S)))
  out <- list(grad = g, se_bhhh = sqrt(pmax(diag(V_bhhh), 0)), V_bhhh = V_bhhh)
  if (hessian) {
    hh <- pmax(abs(v) * 1e-3, 1e-4); f0 <- em_loglik(v, EM); H <- matrix(0, np, np)
    for (j in seq_len(np)) for (k in j:np) {
      if (j == k) { vp <- v; vm <- v; vp[j] <- v[j] + hh[j]; vm[j] <- v[j] - hh[j]
        H[j, j] <- (em_loglik(vp, EM) - 2 * f0 + em_loglik(vm, EM)) / hh[j]^2
      } else {
        e <- function(sj, sk) { x <- v; x[j] <- x[j] + sj * hh[j]; x[k] <- x[k] + sk * hh[k]; em_loglik(x, EM) }
        H[j, k] <- H[k, j] <- (e(1, 1) - e(1, -1) - e(-1, 1) + e(-1, -1)) / (4 * hh[j] * hh[k]) } }
    V <- tryCatch(solve(-H), error = function(e) MASS_ginv(-H))
    out$H <- H; out$V <- V; out$se <- sqrt(pmax(diag(V), 0))
  } else { out$V <- V_bhhh; out$se <- out$se_bhhh }
  out
}
MASS_ginv <- function(X) { s <- svd(X); d <- ifelse(s$d > max(s$d) * 1e-10, 1 / s$d, 0)
  s$v %*% (d * t(s$u)) }

## dynamic prediction: P(T <= horizon | T > s, PANSS history up to s), plug-in
## estimates, integrating over p(b | history, T > s) by adaptive quadrature
em_predict <- function(v, at, hist, s, horizon = 8, k = 5) {
  th <- em_unpack(v); G <- em_grid(k)
  qS <- em_quad(s); qH <- em_quad(horizon)
  sp <- split(seq_len(nrow(hist)), factor(as.character(hist$PatientID), levels = as.character(at$PatientID)))
  vapply(seq_len(nrow(at)), function(i) {
    r <- sp[[i]]; u <- c(at$Hal[i], at$Dose[i])
    mu <- sum(u * th$bcov); eta <- sum(u * th$gam)
    nd <- em_nodes(hist$PANSS[r], em_X(hist$week[r]), mu, th, G)
    lSs <- em_lS(qS, nd$Bb, mu, eta, th); lSh <- em_lS(qH, nd$Bb, mu, eta, th)
    lw <- nd$base + lSs; w <- exp(lw - max(lw)); w <- w / sum(w)
    sum(w * (1 - exp(lSh - lSs)))
  }, 0)
}

## ---------------------------------------------------------------------------
## The same exact predictor for parameters given directly (not as the packed
## vector) and a piecewise-constant baseline on ANY set of cutpoints. Used to
## turn another package's estimates into dynamic predictions.
##   th: beta (4), bcov (2), sigma, Dm (4x4), gam (2), a1, a2, bsg (one per piece)
##   cuts: left ends of the pieces, starting at 0
em_theta <- function(th) {
  ch <- chol(th$Dm); th$Dinv <- chol2inv(ch); th$Dld <- 2 * sum(log(diag(ch))); th }
em_quad_g <- function(b, cuts) {
  if (is.na(b) || b <= 1e-12) return(NULL)
  inner <- cuts[cuts > 0 & cuts < b]
  cv <- sort(unique(c(0, inner, b))); lo <- head(cv, -1); hi <- cv[-1]
  t <- as.numeric(outer(EM_GL$nodes, (hi - lo) / 2) + rep((hi + lo) / 2, each = length(EM_GL$nodes)))
  w <- as.numeric(outer(EM_GL$weights, (hi - lo) / 2))
  k <- pmin(pmax(findInterval(t, cuts, left.open = TRUE), 1), length(cuts))
  H <- matrix(0, length(t), length(cuts)); H[cbind(seq_along(t), k)] <- 1
  list(w = w, X = em_X(t), dX = em_dX(t), H = H)
}
em_predict_th <- function(th, at, hist, s, horizon = 8, cuts = c(0, 1, 2, 4, 6), k = 5) {
  th <- em_theta(th); G <- em_grid(k)
  if (length(th$bsg) != length(cuts)) stop("one baseline value is needed per piece")
  qS <- em_quad_g(s, cuts); qH <- em_quad_g(horizon, cuts)
  sp <- split(seq_len(nrow(hist)), factor(as.character(hist$PatientID), levels = as.character(at$PatientID)))
  vapply(seq_len(nrow(at)), function(i) {
    r <- sp[[i]]; u <- c(at$Hal[i], at$Dose[i])
    mu <- sum(u * th$bcov); eta <- sum(u * th$gam)
    nd <- em_nodes(hist$PANSS[r], em_X(hist$week[r]), mu, th, G)
    lSs <- em_lS(qS, nd$Bb, mu, eta, th); lSh <- em_lS(qH, nd$Bb, mu, eta, th)
    lw <- nd$base + lSs; w <- exp(lw - max(lw)); w <- w / sum(w)
    sum(w * (1 - exp(lSh - lSs)))
  }, 0)
}
