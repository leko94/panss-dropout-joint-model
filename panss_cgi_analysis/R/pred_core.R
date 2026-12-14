## ===========================================================================
## pred_core.R  -  independent plug-in prediction for the joint models (plan section 6).
##   pi(s) = P(T <= 8 | T > s, Y(s)) = E[S(s|b) - S(8|b)] / E[S(s|b)],
## where the expectation is over p(b | Y(s)) from the longitudinal model alone. For Gaussian
## markers that posterior is exactly normal, so plain Monte Carlo from it is unbiased and the
## survival-to-s term enters as a weight (importance sampling with the exact proposal).
## th = list(markers = list(<name> = list(beta, sigma, X = f(t), Z = f(t), re = index in b)),
##           D, assoc = list(list(marker, type = "value"|"slope"|"back", eps, alpha)),
##           cuts = piece starts, lh0 = log baseline per piece)
## ===========================================================================
NS_P <- function(t) splines::ns(t, knots = c(1, 4), Boundary.knots = c(0, 8))
NS_C <- function(t) splines::ns(t, knots = 2, Boundary.knots = c(0, 8))
X_P <- function(t) cbind(1, NS_P(t))
X_C3 <- function(t) cbind(1, NS_C(t))

GL7 <- local({ x <- c(-0.9491079123427585, -0.7415311855993945, -0.4058451513773972, 0,
                     0.4058451513773972, 0.7415311855993945, 0.9491079123427585)
               w <- c(0.1294849661688697, 0.2797053914892766, 0.3818300505051189, 0.4179591836734694,
                      0.3818300505051189, 0.2797053914892766, 0.1294849661688697); list(x = x, w = w) })
## quadrature nodes and weights on (a, b] split at the baseline pieces
quad_nodes <- function(a, b, cuts) {
  br <- sort(unique(c(a, b, cuts[cuts > a & cuts < b]))); u <- c(); w <- c(); piece <- c()
  for (i in seq_len(length(br) - 1)) { l <- br[i]; r <- br[i + 1]
    u <- c(u, (r - l) / 2 * GL7$x + (r + l) / 2); w <- c(w, (r - l) / 2 * GL7$w) }
  list(u = u, w = w, piece = findInterval(u, cuts))
}
## m_k(t) for N draws of b: N x length(t)
traj <- function(mk, b, t) {
  f <- as.numeric(mk$X(t) %*% mk$beta)
  matrix(f, nrow(b), length(t), byrow = TRUE) + b[, mk$re, drop = FALSE] %*% t(mk$Z(t))
}
assoc_term <- function(th, a, b, t) {
  mk <- th$markers[[a$marker]]
  switch(a$type,
    value = traj(mk, b, t),
    slope = { h <- 1e-4; (traj(mk, b, t + h) - traj(mk, b, t - h)) / (2 * h) },
    back  = { e <- a$eps; (traj(mk, b, t) - traj(mk, b, t - e)) / e })
}
log_hazard <- function(th, b, t) {
  eta <- matrix(th$lh0[findInterval(t, th$cuts)], nrow(b), length(t), byrow = TRUE)
  for (a in th$assoc) eta <- eta + a$alpha * assoc_term(th, a, b, t)
  eta
}
cumhaz <- function(th, b, a, bnd) {          # N-vector of integral_a^bnd h
  if (bnd <= a) return(rep(0, nrow(b)))
  q <- quad_nodes(a, bnd, th$cuts)
  as.numeric(exp(log_hazard(th, b, q$u)) %*% q$w)
}
## posterior of b given the history (all markers, Gaussian), then the prediction
post_b <- function(th, hist) {
  q <- nrow(th$D); ZtRiZ <- matrix(0, q, q); ZtRir <- rep(0, q)
  for (nm in names(th$markers)) { mk <- th$markers[[nm]]; y <- hist[[nm]]; if (!is.null(mk$tf)) y <- mk$tf(y); ok <- !is.na(y)
    if (!any(ok)) next
    t <- hist$week[ok]; Z <- matrix(0, sum(ok), q); Z[, mk$re] <- mk$Z(t)
    r <- y[ok] - as.numeric(mk$X(t) %*% mk$beta)
    ZtRiZ <- ZtRiZ + crossprod(Z) / mk$sigma^2; ZtRir <- ZtRir + as.numeric(crossprod(Z, r)) / mk$sigma^2 }
  V <- solve(solve(th$D) + ZtRiZ); V <- (V + t(V)) / 2
  list(mean = as.numeric(V %*% ZtRir), V = V)
}
ex_predict <- function(th, hist, s, horizon = HORIZON, N = 20000L, seed = SEED_MCMC) {
  pb <- post_b(th, hist)
  set.seed(seed)
  b <- matrix(stats::rnorm(N * length(pb$mean)), N) %*% chol(pb$V) + matrix(pb$mean, N, length(pb$mean), byrow = TRUE)
  Hs <- cumhaz(th, b, 0, s); Ht <- Hs + cumhaz(th, b, s, horizon)
  Ss <- exp(-Hs); St <- exp(-Ht)
  sum(Ss - St) / sum(Ss)
}
