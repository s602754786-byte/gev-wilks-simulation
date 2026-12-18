# Each row of T is one sqrt(n)-scaled estimation error in gamma, mu, sigma order.
project_T <- function(T, a, Sigma) {
  stopifnot(is.numeric(a), length(a)==3L, all(is.finite(a)), any(a!=0),
            ncol(T)==3L, all(dim(Sigma)==3L))
  if (!is.null(names(a))) {
    stopifnot(setequal(names(a), parameters))
    a <- a[parameters]
  }
  a <- a/max(abs(a))
  drop(T %*% a)/sqrt(drop(crossprod(a, Sigma %*% a)))
}

scaled_errors <- function(fits, model) {
  stopifnot(length(unique(fits$n))==1, all(fits$gamma0==model$theta[1]))
  sqrt(fits$n[1])*sweep(as.matrix(fits[, parameters]), 2, model$theta, "-")
}

summarize_cell <- function(f, model) {
  valid <- f$status=="ok"
  m <- sum(valid)
  if (m < 2) stop("Insufficient valid fits for cell ", f$cell[1])
  T <- scaled_errors(f, model)
  Z <- sweep(T, 2, sqrt(diag(model$Sigma)), "/")
  D2 <- rowSums((T %*% model$I)*T)
  stopifnot(all(is.finite(Z[valid,])), all(is.finite(D2[valid])), all(D2[valid]>=0),
            all(is.na(D2[!valid])),
            max(abs(D2[valid]-rowSums((T[valid,] %*% t(chol(model$I)))^2))) < 1e-8)
  for (j in 1:3)
    stopifnot(max(abs(project_T(T[valid,], diag(3)[,j], model$Sigma)-Z[valid,j])) < 1e-9)
  standardized <- data.frame(cell=f$cell, id=f$id, Z_gamma=Z[,1], Z_mu=Z[,2],
                             Z_sigma=Z[,3], D2=D2)
  counts <- c(D2=sum(D2[valid] > qchisq(.95,3)),
              colSums(abs(Z[valid,]) > qnorm(.975)))
  half <- qnorm(.975)*sqrt(.05*.95/m)
  diagnostic <- data.frame(gamma0=f$gamma0[1], n=f$n[1], total=nrow(f), valid=m,
                           failed=sum(!valid), failure_rate=mean(!valid),
                           retried=sum(f$attempts>1, na.rm=TRUE),
                           noted=sum(nzchar(f$notes)), boundary=sum(f$boundary),
                           gamma_le_minus_half=sum(f$gamma[valid] <= -.5),
                           mc_low_pct=100*(.05-half), mc_high_pct=100*(.05+half))
  list(standardized=standardized, diagnostic=diagnostic, counts=counts, rates=counts/m,
       T=if (f$gamma0[1]==0) T[valid,,drop=FALSE] else NULL)
}

make_table <- function(results) {
  rates <- do.call(rbind, lapply(results, "[[", "rates"))
  percentages <- rbind(rates, rep(.05,4))
  tab <- data.frame(c(sprintf("%.2f",shapes),"Theoretical"),
                    apply(percentages,2,function(z) sprintf("%.2f%%",100*z)),
                    check.names=FALSE)
  names(tab) <- c("Shape γ₀", "D² > 7.8147", "abs(Zγ) > 1.96",
                  "abs(Zμ) > 1.96", "abs(Zσ) > 1.96")
  tab
}
