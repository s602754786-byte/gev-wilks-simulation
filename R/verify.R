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
ok <- matrix(TRUE,nrow(f),5)
ok[,5] <- 1+3*f$gamma0>0
# A return period beyond the endpoint is infinite, not a failed profile.
values <- read.csv("04_profile_likelihood/True_values.csv",check.names=FALSE)
stopifnot(identical(values[[1]],shapes), all(values[[2]]==0), all(values[[3]]==1),
          all(is.infinite(values[[5]])==(1+3*shapes<=0)), all(values[[5]]>1),
          identical(is.finite(values[[5]][match(f$gamma0,shapes)]),ok[,5]))
for (i in seq_along(shapes)) {
  g <- shapes[i]
  cdf <- function(x) {
    if (g<0 && x>=-1/g) return(1)
    exp(-if (g==0) exp(-x) else (1+g*x)^(-1/g))
  }
  stopifnot(abs(cdf(values[[4]][i])-.99)<1e-12,
            abs(1-cdf(3)-1/values[[5]][i])<1e-12)
}
stopifnot(identical(f$simulation_id,seq_len(B*nrow(design))),identical(f$simulation_id,profiles$simulation_id),
          identical(lan$simulation_id,f$simulation_id[f$gamma0 > -0.5]),
          identical(names(study$theory),shape_key(regular_shapes)),
          all(f$status=="ok"),all(f$sigma>0),all(f$gradient<=1e-5),!any(f$boundary),
          all(f$loglik_mle>=f$loglik_null),all(is.na(profiles$data$valid)==!ok),all(profiles$data$valid[ok]),
          all(profiles$data$converged[ok]),!any(profiles$data$corrected[ok]),
          all(is.na(profiles$data$lp)==!ok),all((profiles$data$lp>=f$loglik_null-1e-7)[ok]),
          all((profiles$data$lp<=f$loglik_mle)[ok]),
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

read_rate <- function(folder,index,g) {
  path <- list.files(folder,pattern=paste0("^Table_",index,"_"),full.names=TRUE)
  stopifnot(length(path)==1L)
  tab <- read.csv(path,colClasses="character",check.names=FALSE)
  grid <- if (folder=="01_mle_normality") regular_shapes else shapes
  shape_index <- match(g,grid)
  stopifnot(!is.na(shape_index),nrow(tab)==length(grid)+1L,
            all(tab[seq_along(grid),1]==sprintf("%.2f",grid)))
  # Match every published row to the CSV for this sample size.
  doc <- readLines(file.path(folder,"README.md"),encoding="UTF-8")
  start <- grep(paste0("](",basename(path),")"),doc,fixed=TRUE)
  stopifnot(length(start)==1L)
  lines <- doc[seq_along(doc)>start & startsWith(doc,"| ")]
  format_row <- function(x) paste0("| ",paste(x,collapse=" | ")," |")
  stopifnot(lines[1]==format_row(names(tab)),
            all(lines[seq_len(nrow(tab))+2L]==apply(tab,1,format_row)))
  unname(unlist(tab[shape_index,-1]))
}

for (j in seq_len(nrow(design))) {
  g <- design$gamma0[j]
  n <- design$n[j]
  keep <- f$cell==j
  b <- f[keep,]
  stopifnot(identical(b$id,1:5000),all(b$n==n),all(b$gamma0==g))
  # Both likelihood diagnostics apply on either side of the DQM boundary.
  check_rate <- function(folder,expected) {
    actual <- read_rate(folder,match(n,sizes),g)
    want <- ifelse(is.na(expected),"N/A",sprintf("%.2f%%",100*expected))
    stopifnot(length(actual)==length(want),all(actual==want))
  }
  lr <- 2*(b$loglik_mle-b$loglik_null)
  plr <- 2*(b$loglik_mle-profiles$data$lp[keep,])
  check_rate("03_lrt_chi_square",mean(pchisq(lr,3)>.95))
  check_rate("04_profile_likelihood",colMeans(pchisq(plr,1)<=.95))
  if (!regular[j]) next
  model <- study$theory[[shape_key(g)]]
  est <- as.matrix(b[parameters])
  h <- sqrt(n)*sweep(est,2,truth(g),"-")
  distance <- mahalanobis(est,truth(g),model$Sigma/n)
  marginal <- sweep(h,2,sqrt(diag(model$Sigma)),"/")
  rates <- c(mean(pchisq(distance,3)>.95),colMeans(2*pnorm(-abs(marginal))<.05))
  check_rate("01_mle_normality",rates)
  z <- lan[match(b$simulation_id,lan$simulation_id),]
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
message("Verified all 222 percentages, six N/A entries, seven information matrices, projection scaling and signed LAN remainders.")
