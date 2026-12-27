# Parameters are always ordered as shape, location, scale, except inside nlminb.
parameters <- c("gamma", "mu", "sigma")
regular_shapes <- c(-0.40, -0.25, 0, 0.25, 0.50, 0.75, 1)
shapes <- c(-0.60, regular_shapes)
sizes <- c(100L, 1000L, 10000L)
# Append cells 19--21 and 22--24 so that the original IDs and RNG streams stay fixed.
design <- rbind(expand.grid(gamma0 = regular_shapes[-1], n = sizes),
                data.frame(gamma0 = -0.40, n = sizes),
                data.frame(gamma0 = -0.60, n = sizes))
regular <- design$gamma0 > -0.5
cells_at <- function(n, grid=shapes) {
  cells <- which(design$n==n)
  cells[match(grid,design$gamma0[cells])]
}
B <- 5000L
truth <- function(g) setNames(c(g, 0, 1), parameters)
shape_key <- function(g) sprintf("%.2f", g)
lower <- c(-0.99, -20, -5)
upper <- c(3, 20, 5)

# Y is standard Gumbel, U = exp(-Y) is standard exponential.
gev_transform <- function(y, g) if (g == 0) y else expm1(g*y)/g
simulate_gev <- function(n, g) gev_transform(-log(rexp(n)), g)

# Scores with respect to the original scale, not its logarithm.
score0 <- function(x) {
  a <- -expm1(-x)
  cbind(gamma=-x + 0.5*x^2*a, mu=a, sigma=x*a-1)
}

# Differentiate -log(sigma)-log(t)-w-exp(-w), where w=log(t)/g.
# In particular, -dw/dg = (log1p(u)-u/(1+u))/g^2 at fixed y.
gev_score <- function(x,theta) {
  g <- theta[1]
  scale <- theta[3]
  stopifnot(all(is.finite(theta)),scale>0,all(is.finite(x)))
  y <- (x-theta[2])/scale
  if (g==0) {
    score <- score0(y)
    score[,2:3] <- score[,2:3]/scale
    return(score)
  }
  u <- g*y
  t <- 1+u
  if (any(t<=0)) stop("Observation outside true support")
  log_t <- log1p(u)
  one_minus_a <- -expm1(-log_t/g)
  minus_dw <- numeric(length(y))
  small <- abs(u)<1e-3
  # The numerator starts at u^2/2. Avoid cancellation near the origin.
  v <- u[small]
  minus_dw[small] <- y[small]^2*(.5+v*(-2/3+v*(.75+v*(-.8+v*5/6))))
  minus_dw[!small] <- (log_t[!small]-u[!small]/t[!small])/g^2
  location <- (g+one_minus_a)/(scale*t)
  cbind(gamma=one_minus_a*minus_dw-y/t,mu=location,sigma=y*location-1/scale)
}

# Score for one observation at (g, 0, 1), expressed in terms of y.
score_y <- function(y, g) {
  a <- 1 + g - exp(-y)
  r <- gev_transform(y, -g)
  derivative <- if (g == 0) -y^2/2 else (r-y)/g
  cbind(gamma = -y - a*derivative, mu = a*exp(-g*y), sigma = a*r - 1)
}

information <- function(g) {
  stopifnot(g > -0.5)
  # Integrate over the full real line. Beyond these floating point cutoffs
  # even the slowest relevant right tail decays as a polynomial times exp(-y/5).
  integral <- function(i, j) {
    integrand <- function(y) {
      ans <- numeric(length(y))
      keep <- y > -6 & y < 300
      v <- y[keep]
      s <- score_y(v, g)
      ans[keep] <- s[, i] * (if (j == 0) 1 else s[, j]) * exp(-v - exp(-v))
      ans
    }
    sum(vapply(list(c(-6, 0), c(0, 15), c(15, 300)), function(interval)
      integrate(integrand, interval[1], interval[2], rel.tol=1e-11,
                abs.tol=1e-12, subdivisions=500L, stop.on.error=TRUE)$value, 0.0))
  }
  I <- matrix(0, 3, 3, dimnames = list(parameters, parameters))
  for (i in 1:3) for (j in 1:i) I[i,j] <- I[j,i] <- integral(i, j)
  Sigma <- chol2inv(chol(I))
  dimnames(Sigma) <- dimnames(I)
  stopifnot(isSymmetric(I), isSymmetric(Sigma), all(diag(chol(Sigma)) > 0),
            max(abs(I %*% Sigma - diag(3))) < 1e-10,
            max(abs(vapply(1:3, integral, 0.0, j=0))) < 1e-9,
            abs(I[2,2] - (1+g)^2 * gamma(1+2*g)) < 1e-9)
  list(theta=truth(g), I=I, Sigma=Sigma)
}

# Average negative log likelihood and its gradient in (gamma, mu, log sigma).
# This extends the project's cached nlminb objective to all shapes.
likelihood <- function(x) {
  previous <- NULL
  value <- NULL
  function(p) {
    if (identical(previous, p)) return(value)
    g <- p[1]
    sigma <- exp(p[3])
    z <- (x-p[2])/sigma
    t <- g*z
    if (any(t <= -1)) return(list(nll=Inf, grad=rep(NA_real_, 3)))
    if (max(abs(t)) < 1e-3) {
      w <- z*(1+t*(-1/2+t*(1/3+t*(-1/4+t/5))))
      dw <- z^2*(-1/2+t*(2/3+t*(-3/4+t*4/5)))
    } else {
      w <- log1p(t)/g
      dw <- (z/(1+t)-w)/g
    }
    u <- exp(-w)
    if (any(!is.finite(u))) return(list(nll=Inf, grad=rep(NA_real_, 3)))
    a <- 1+g-u
    b <- a/(1+t)
    value <<- list(nll=p[3]+mean((1+g)*w+u),
                   grad=c(mean(w+a*dw), -mean(b)/sigma, 1-mean(b*z)))
    previous <<- p
    value
  }
}

# Estimate a starting shape from three equally spaced Gumbel quantiles.
# Limit only the start and make it feasible using the observed extrema.
starting_point <- function(x) {
  y <- c(-0.8, 0.2, 1.2)
  k <- ceiling(length(x)*exp(-exp(-y)))
  q <- sort.int(x, partial=k)[k]
  g <- max(-0.45, min(1.5, log((q[3]-q[2])/(q[2]-q[1]))))
  z <- gev_transform(y, g)
  s <- (q[3]-q[1])/(z[3]-z[1])
  mu <- q[2] - s*z[2]
  mu <- max(-19, min(19, mu))
  s <- max(s, 1.02*max(-g*(range(x)-mu)), exp(-4.9))
  if (!is.finite(s) || s >= exp(4.9)) return(c(0, 0, 0))
  c(g, mu, log(s))
}

# A central-difference curvature check uses only the score, with a shorter
# step near a support endpoint. The Hessian is discarded after this check.
positive_curvature <- function(p, evaluate) {
  H <- matrix(0, 3, 3)
  for (j in 1:3) {
    step <- rep(0, 3)
    step[j] <- 1e-5
    for (attempt in 1:6) {
      slope <- (evaluate(p+step)$grad - evaluate(p-step)$grad)/(2*step[j])
      if (all(is.finite(slope))) break
      step[j] <- step[j]/10
    }
    if (!all(is.finite(slope))) return(FALSE)
    H[,j] <- slope
  }
  min(eigen((H+t(H))/2, symmetric=TRUE, only.values=TRUE)$values) > 0
}

fit_gev <- function(x) {
  evaluate <- likelihood(x)
  notes <- character()
  record <- function(message) notes <<- c(notes, message)
  result <- function(status, attempt, p=rep(NA_real_, 3), grad=NA_real_, boundary=FALSE) {
    list(gamma=p[1], mu=p[2], sigma=exp(p[3]), status=status,
         attempts=attempt, boundary=boundary, gradient=grad,
         notes=paste(unique(notes), collapse=" | "))
  }
  if (any(!is.finite(x))) return(result("invalid_sample", 0L))
  start <- starting_point(x)
  for (attempt in 1:3) {
    if (attempt == 2) start <- c(0, median(x), 0)
    if (attempt == 3) {
      # Same data, new start. Refine the simplex solution by the analytic score.
      proposal <- tryCatch(optim(c(0,0,0), function(p) {
        if (any(p <= lower | p >= upper)) return(1e30)
        value <- evaluate(p)$nll
        if (is.finite(value)) value else 1e30
      }, method="Nelder-Mead", control=list(reltol=1e-12, maxit=1200)),
      error=function(e) { record(conditionMessage(e)); NULL })
      if (is.null(proposal)) return(result("simplex_error", attempt))
      if (proposal$convergence != 0) record(paste("simplex code", proposal$convergence))
      start <- proposal$par
    }
    fit <- tryCatch(withCallingHandlers(
      nlminb(start, function(p) evaluate(p)$nll, function(p) evaluate(p)$grad,
             lower=lower, upper=upper,
             control=list(rel.tol=1e-11, sing.tol=1e-14, x.tol=1e-8,
                          iter.max=250L, eval.max=500L)),
      warning=function(w) { record(conditionMessage(w)); invokeRestart("muffleWarning") }),
      error=function(e) { record(conditionMessage(e)); NULL })
    if (is.null(fit)) {
      status <- "optimizer_error"
    } else if (fit$convergence != 0L) {
      status <- "nonconvergence"
      record(paste("nlminb", fit$convergence, fit$message))
    } else {
      p <- fit$par
      sigma <- exp(p[3])
      if (!all(is.finite(p)) || !is.finite(fit$objective) || sigma <= 0 ||
          any(1+p[1]*(range(x)-p[2])/sigma <= 0)) {
        status <- "invalid_estimate"
      } else {
        score <- evaluate(p)$grad
        left <- p-lower < 1e-7
        right <- upper-p < 1e-7
        score[left] <- pmin(score[left], 0)
        score[right] <- pmax(score[right], 0)
        if (!all(is.finite(score)) || max(abs(score)) > 1e-5) {
          status <- "large_gradient"
        } else if (!positive_curvature(p, evaluate)) {
          status <- "curvature_failed"
        } else {
          return(result("ok", attempt, p, max(abs(score)), any(left | right)))
        }
      }
    }
    record(paste("attempt", attempt, status))
  }
  result(status, 3L)
}

# Reconstruct the same independent stream for each cell and substream for each ID.
stream_starts <- function(seed) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  streams <- vector("list", nrow(design))
  streams[[1]] <- .Random.seed
  for (j in 2:nrow(design)) streams[[j]] <- parallel::nextRNGStream(streams[[j-1]])
  streams
}
