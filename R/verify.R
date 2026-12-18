# Independent numerical checks on the bundled study. Run from the repository root.
source("R/gev.R")
source("01_mle_normality/statistics.R")

# Each term is coefficient * U^power * (-log U)^degree for U ~ Exp(1).
# The expected product follows from derivatives of Gamma(1 + power).
moment <- function(power, degree) {
  x <- 1+power
  stopifnot(x>0)
  a <- -digamma(x)
  b <- trigamma(x)
  c3 <- -psigamma(x,2)
  c4 <- psigamma(x,3)
  gamma(x)*switch(as.integer(degree+1), 1, a, a^2+b, a^3+3*a*b+c3,
                  a^4+6*a^2*b+3*b^2+4*a*c3+c4)
}
analytic_I <- function(g) {
  if (g==0) {
    terms <- list(rbind(c(-1,0,1),c(.5,0,2),c(-.5,1,2)),
                  rbind(c(1,0,0),c(-1,1,0)),
                  rbind(c(-1,0,0),c(1,0,1),c(-1,1,1)))
  } else {
    terms <- list(rbind(c(1/g,0,1),c(-1/g,1,1),c(-(1+g)/g^2,0,0),
                        c(1/g^2,1,0),c((1+g)/g^2,g,0),c(-1/g^2,g+1,0)),
                  rbind(c(1+g,g,0),c(-1,g+1,0)),
                  rbind(c(1/g,0,0),c(-1/g,1,0),c(-(1+g)/g,g,0),c(1/g,g+1,0)))
  }
  I <- matrix(0,3,3)
  for (i in 1:3) for (j in 1:3) {
    for (row in seq_len(nrow(terms[[i]]))) for (col in seq_len(nrow(terms[[j]]))) {
      u <- terms[[i]][row,]
      v <- terms[[j]][col,]
      I[i,j] <- I[i,j]+u[1]*v[1]*moment(u[2]+v[2],u[3]+v[3])
    }
  }
  I
}
study <- readRDS("data/study.rds")
f <- study$fits
profiles <- readRDS("data/profiles.rds")
lan <- readRDS("data/lan.rds")
stopifnot(identical(f$simulation_id,1:90000),identical(f$simulation_id,profiles$simulation_id),
          identical(lan$simulation_id,f$simulation_id),
          all(f$status=="ok"),all(f$sigma>0),all(f$gradient<=1e-5),!any(f$boundary),
          all(f$loglik_mle>=f$loglik_null),all(profiles$data$valid),
          all(profiles$data$converged),!any(profiles$data$corrected),
          all(profiles$data$lp>=f$loglik_null-1e-7),all(profiles$data$lp<=f$loglik_mle),
          all(profiles$audit$max_residual<=1e-9))
RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
set.seed(764301L)
v <- matrix(rnorm(300),ncol=3,byrow=TRUE)
stopifnot(identical(study$shown,1:6),max(abs(v/sqrt(rowSums(v^2))-study$directions))<1e-13)
for (model in study$theory) {
  stopifnot(isSymmetric(model$I),all(diag(chol(model$I))>0),
            max(abs(analytic_I(model$theta[[1]])-model$I))<1e-10,
            max(abs(solve(model$I)-model$Sigma))<1e-12)
}

read_rate <- function(folder,index,shape_index) {
  path <- list.files(folder,pattern=paste0("^Table_",index,"_"),full.names=TRUE)
  stopifnot(length(path)==1L)
  tab <- read.csv(path,colClasses="character",check.names=FALSE)
  stopifnot(tab[shape_index,1]==sprintf("%.2f",shapes[shape_index]))
  unname(unlist(tab[shape_index,-1]))
}

for (j in seq_len(nrow(design))) {
  g <- design$gamma0[j]
  n <- design$n[j]
  keep <- f$cell==j
  b <- f[keep,]
  stopifnot(identical(b$id,1:5000),all(b$n==n),all(b$gamma0==g))
  model <- study$theory[[shape_key(g)]]
  est <- as.matrix(b[parameters])
  h <- sqrt(n)*sweep(est,2,truth(g),"-")
  distance <- mahalanobis(est,truth(g),model$Sigma/n)
  marginal <- sweep(h,2,sqrt(diag(model$Sigma)),"/")
  rates <- c(mean(pchisq(distance,3)>.95),colMeans(2*pnorm(-abs(marginal))<.05))
  lr <- 2*(b$loglik_mle-b$loglik_null)
  plr <- 2*(b$loglik_mle-profiles$data$lp[keep,])
  expected <- list(rates,mean(pchisq(lr,3)>.95),colMeans(pchisq(plr,1)<=.95))
  dirs <- c("01_mle_normality","03_lrt_chi_square","04_profile_likelihood")
  for (k in 1:3) {
    actual <- read_rate(dirs[k],match(n,sizes),match(g,shapes))
    stopifnot(all(actual==sprintf("%.2f%%",100*expected[[k]])))
  }
  z <- lan[keep,]
  S <- as.matrix(z[paste0("S_",parameters)])
  remainder <- b$loglik_mle-b$loglik_null-rowSums(h*S)+distance/2
  stopifnot(max(abs(z$remainder-remainder))<1e-10)
  # Cross-check the analytic score at the true parameter using Gumbel coordinates.
  y <- c(-2,-.25,0,1e-8,.5,1.5,4,7)
  x <- gev_transform(y,g)
  stopifnot(max(abs(gev_score(x,truth(g))-score_y(y,g)))<1e-9)
  if (g==0) {
    for (i in seq_len(nrow(v))) {
      a <- v[i,]
      reference <- drop(h%*%a)/sqrt(sum(a*(model$Sigma%*%a)))
      stopifnot(max(abs(reference-project_T(h,a,model$Sigma)))<1e-10)
    }
  }
}
message("Verified all 180 main percentages, six information matrices, projection scaling and signed LAN remainders.")
