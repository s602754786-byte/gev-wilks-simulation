targets <- c("shape","location","scale","return_level","return_period")
critical <- qchisq(.95,df=1)
threshold <- 3
level_y <- -log(-log1p(-.01))

compile_kernel <- function() {
  here <- getwd()
  tmp <- tempfile("gev_kernel_")
  dir.create(tmp)
  file.copy("R/derivatives.c",tmp)
  setwd(tmp)
  on.exit(setwd(here))
  build <- system2(file.path(R.home("bin"),"R"),c("CMD","SHLIB","derivatives.c"),
                   stdout=TRUE,stderr=TRUE)
  if (!is.null(attr(build,"status"))) stop(paste(build,collapse="\n"))
  dyn.load(file.path(tmp,paste0("derivatives",.Platform$dynlib.ext)))
}

# Quantile q at Gumbel coordinate y. The same mapping fixes F(3) for the period.
target_values <- function(g) {
  # At or above a finite upper endpoint T is infinite. There is no
  # regular scalar quantile constraint for a chi-square(1) inversion.
  if (g<0 && 1+g*threshold<=0) {
    period <- Inf
    period_y <- NA_real_
  } else {
    w <- if (g==0) threshold else log1p(g*threshold)/g
    period <- 1/(-expm1(-exp(-w)))
    period_y <- -log(-log1p(-1/period))
    stopifnot(abs(period_y-w)<1e-12)
  }
  list(g=g, p0=c(g,0,0), q=c(gev_transform(level_y,g),threshold),
       y=c(level_y,period_y), period=period)
}

# h(g) = expm1(g*y)/g. Return the first two derivatives of log h as well.
quantile_terms <- function(g,y) {
  t <- g*y
  h <- gev_transform(y,g)
  if (abs(t)<.005) {
    d1 <- y*(.5+t*(1/12+t^2*(-1/720+t^2/30240)))
    d2 <- y^2*(1/12+t^2*(-1/240+t^2/6048))
  } else {
    d1 <- y/(-expm1(-t))-1/g
    d2 <- 1/g^2-y^2*exp(t)/expm1(t)^2
  }
  c(h,d1,d2)
}

# For fixed q and y use nuisance coordinates (gamma, v), where
# v = q*log(sigma*h(gamma)/q). This is a one-to-one rescaling of log sigma.
# It keeps the location calculation stable even when q is about 100.
map_quantile <- function(b,q,y) {
  h <- quantile_terms(b[1],y)
  v <- b[2]/q
  p <- c(b[1],-q*expm1(v),v+log(q/h[1]))
  list(p=p,J=matrix(c(1,0,-h[2],0,-exp(v),1/q),3,2),
       dgg=-h[3],dvv=-exp(v)/q)
}

profile_problem <- function(x, k, target, estimate) {
  simple <- k<=3L
  if (simple) {
    free <- (1:3)[-k]
    J <- diag(3)[,free]
    start <- estimate[free]
    base <- target$p0[free]
  } else {
    q <- target$q[k-3L]
    y <- target$y[k-3L]
    # Preserve the unrestricted location and scale to first order by
    # correcting shape along the fixed quantile surface.
    v <- q*log1p(-estimate[2]/q)
    h <- quantile_terms(estimate[1],y)
    g <- estimate[1]+(log(q/h[1])+v/q-estimate[3])/h[2]
    start <- c(g,v)
    base <- c(target$g,0)
  }
  evaluate <- function(b) {
    if (simple) {
      p <- target$p0
      p[free] <- b
    } else {
      map <- map_quantile(b,q,y)
      p <- map$p
      J <- map$J
    }
    if (any(!is.finite(p)) || any(p<lower | p>upper)) return(NULL)
    value <- .Call("gev_derivatives",x,p)
    if (is.null(value) || any(!is.finite(value))) return(NULL)
    score <- value[2:4]
    H <- matrix(value[c(5,6,7,6,8,9,7,9,10)],3,3)
    curvature <- crossprod(J,H %*% J)
    if (!simple) {
      curvature[1,1] <- curvature[1,1]+score[3]*map$dgg
      curvature[2,2] <- curvature[2,2]+score[2]*map$dvv
    }
    list(value=value[1],grad=drop(crossprod(J,score)),H=curvature,p=p)
  }
  list(evaluate=evaluate,start=start,base=base)
}

# Damped Newton minimization in the two free coordinates. Check that the
# Hessian is positive definite and use a feasible, decreasing line search.
newton <- function(evaluate,b) {
  current <- evaluate(b)
  if (is.null(current)) return("infeasible_start")
  for (iteration in 1:30) {
    H <- current$H
    determinant <- H[1,1]*H[2,2]-H[1,2]^2
    if (H[1,1]<=0 || determinant<=0) return("curvature")
    s <- current$grad
    step <- c(H[2,2]*s[1]-H[1,2]*s[2],H[1,1]*s[2]-H[1,2]*s[1])/determinant
    gain <- sum(s*step)
    if (max(abs(s))<=1e-7 && gain<=1e-14) return(current)
    for (halving in 0:20) {
      factor <- 2^(-halving)
      candidate <- evaluate(b-factor*step)
      if (!is.null(candidate) &&
          candidate$value<=current$value-1e-4*factor*gain+2e-14) break
    }
    if (halving==20) return("line_search")
    b <- b-factor*step
    current <- candidate
  }
  "iteration_limit"
}

constraint_error <- function(p,k,target) {
  if (k<=3) return(abs(p[k]-target$p0[k]))
  q <- target$q[k-3L]
  y <- target$y[k-3L]
  quantile_error <- abs(p[2]+exp(p[3])*gev_transform(y,p[1])-q)/max(1,q)
  z <- (q-p[2])/exp(p[3])
  if (1+p[1]*z<=0) return(Inf)
  w <- if (p[1]==0) z else log1p(p[1]*z)/p[1]
  period <- 1/(-expm1(-exp(-w)))
  expected <- if (k==4) 100 else target$period
  max(quantile_error,abs(period/expected-1))
}

fit_profile <- function(x,k,target,estimate,ll0,check=FALSE) {
  problem <- profile_problem(x,k,target,estimate)
  ev <- problem$evaluate
  notes <- character()
  for (attempt in 1:3) {
    if (attempt==1L) b <- problem$start
    if (attempt==2L) b <- problem$base
    if (attempt==3L) {
      # Same search region and observations. A simplex start can escape
      # nonpositive curvature encountered on the path from the true parameter.
      simplex <- optim(problem$base,function(b) {
        v <- ev(b)
        if (is.null(v)) 1e30 else v$value
      },method="Nelder-Mead",control=list(reltol=1e-13,maxit=800))
      if (simplex$convergence!=0L) notes <- c(notes,paste0("simplex_",simplex$convergence))
      b <- simplex$par
    }
    candidate <- newton(ev,b)
    if (is.character(candidate)) {
      notes <- c(notes,candidate)
      next
    }
    p <- candidate$p
    residual <- constraint_error(p,k,target)
    ll <- -length(x)*candidate$value
    if (!is.finite(residual) || residual>1e-9) {
      notes <- c(notes,"constraint")
    } else if (ll<ll0-1e-7) {
      notes <- c(notes,"below_null")
    } else {
      if (check) {
        # Independent comparison using the original R objective and optimizer.
        original <- likelihood(x)
        reference <- function(b) {
          if (k<=3L) {
            param <- target$p0
            param[-k] <- b
          } else {
            g <- b[1]
            mu <- target$q[k-3L]-exp(b[2])*gev_transform(target$y[k-3L],g)
            param <- c(g,mu,b[2])
          }
          if (any(param<lower | param>upper)) return(Inf)
          original(param)$nll
        }
        free <- if (k<=3L) (1:3)[-k] else c(1L,3L)
        alt <- nlminb(p[free],reference,lower=lower[free],upper=upper[free],
                      control=list(rel.tol=1e-12,iter.max=200))
        stopifnot(abs(ll+length(x)*original(p)$nll)<1e-7,
                  length(x)*(candidate$value-alt$objective)<1e-6)
      }
      return(list(ll=ll,p=p,ok=TRUE,attempt=attempt,residual=residual,
                  gradient=max(abs(candidate$grad)),notes=paste(notes,collapse=";")))
    }
  }
  list(ll=NA_real_,p=rep(NA_real_,3),ok=FALSE,attempt=3L,residual=NA_real_,
       gradient=NA_real_,notes=paste(notes,collapse=";"))
}


# Recheck the full maximum if a constrained solution improves the saved value.
refine_full <- function(x,p,original) {
  fit <- nlminb(p,function(v) original(v)$nll,function(v) original(v)$grad,
                lower=lower,upper=upper,
                control=list(rel.tol=1e-12,sing.tol=1e-14,iter.max=300L))
  v <- original(fit$par)
  if (fit$convergence!=0L || !is.finite(v$nll) ||
      max(abs(v$grad))>1e-5 || !positive_curvature(fit$par,original)) return(NULL)
  # nlminb can stop at the constrained start when the gain is very small.
  # Try one full Newton step, accepting only a checked interior improvement.
  if (all(fit$par==p)) {
    d <- .Call("gev_derivatives",x,p)
    H <- matrix(d[c(5,6,7,6,8,9,7,9,10)],3,3)
    candidate <- tryCatch(p-solve(H,d[2:4]),error=function(e) NULL)
    if (!is.null(candidate) && all(is.finite(candidate)) &&
        all(candidate>lower+1e-7 & candidate<upper-1e-7)) {
      w <- original(candidate)
      if (is.finite(w$nll) && w$nll<v$nll && max(abs(w$grad))<max(abs(v$grad)) &&
          positive_curvature(candidate,original))
        return(list(p=candidate,ll=-length(x)*w$nll))
    }
  }
  list(p=fit$par,ll=-length(x)*v$nll)
}

one_sample <- function(d,i,seed,target,pilot) {
  assign(".Random.seed",seed,envir=.GlobalEnv)
  n <- d$n[i]
  x <- simulate_gev(n,target$g)
  mle <- c(d$gamma[i],d$mu[i],log(d$sigma[i]))
  ll <- d$loglik_mle[i]
  ll0 <- d$loglik_null[i]
  original <- likelihood(x)
  # A replay mismatch must stop the batch before any likelihoods can be mixed.
  delta <- max(abs(c(ll+n*original(mle)$nll,ll0+n*original(target$p0)$nll)))
  if (!is.finite(delta) || delta>1e-8)
    stop("Replayed likelihood mismatch at simulation ",i)
  active <- if (is.finite(target$period)) 1:5 else 1:4
  timings <- numeric(length(active))
  checked <- pilot && d$id[i]==1L
  fit <- vector("list",length(active))
  for (k in active) {
    if (pilot) tick <- proc.time()[3]
    fit[[k]] <- fit_profile(x,k,target,mle,ll0,check=checked)
    if (pilot) timings[k] <- unname(proc.time()[3]-tick)
  }
  lp <- vapply(fit,"[[",0.0,"ll")
  ok <- vapply(fit,"[[",TRUE,"ok")
  notes <- vapply(fit,"[[","","notes")
  attempts <- vapply(fit,"[[",0L,"attempt")
  residual <- vapply(fit,"[[",0.0,"residual")
  gradient <- vapply(fit,"[[",0.0,"gradient")
  negative <- ok & lp>ll
  initial <- ifelse(negative,2*(ll-lp),NA_real_)
  refit <- 0L
  changed <- FALSE
  if (any(negative)) {
    # Re-evaluate the offending totals with the same summation as the archived fit.
    for (k in which(negative)) lp[k] <- -n*original(fit[[k]]$p)$nll
    for (k in which(ok & lp>ll)) {
      refit <- refit+1L
      better <- refine_full(x,fit[[k]]$p,original)
      if (!is.null(better) && better$ll>ll) {
        mle <- better$p
        ll <- better$ll
        changed <- TRUE
      }
      # Check the profile again from a feasible start on the same sample.
      again <- fit_profile(x,k,target,target$p0,ll0)
      attempts[k] <- attempts[k]+again$attempt
      notes[k] <- paste(notes[k],"negative LR recheck",again$notes)
      if (again$ok && again$ll>lp[k]) {
        fit[[k]] <- again
        lp[k] <- -n*original(again$p)$nll
        gradient[k] <- again$gradient
        residual[k] <- again$residual
      }
    }
  }
  if (changed) {
    # Verify a refined maximum against a fresh constrained fit for every target.
    for (k in active) {
      again <- fit_profile(x,k,target,mle,ll0,check=TRUE)
      stopifnot(again$ok)
      if (again$ll>lp[k]) {
        fit[[k]] <- again
        lp[k] <- -n*original(again$p)$nll
        gradient[k] <- again$gradient
        residual[k] <- again$residual
      }
    }
  }
  # All applicable differences use the final, common unrestricted log likelihood.
  LR <- 2*(ll-lp)
  corrected <- rep(FALSE,length(active))
  for (k in which(ok & LR<0)) {
    scale_tol <- 512*.Machine$double.eps*(1+abs(ll))
    if (abs(LR[k])<=scale_tol && max(abs(fit[[k]]$p-mle))<=1e-5) {
      LR[k] <- 0
      corrected[k] <- TRUE
    } else {
      ok[k] <- FALSE
      notes[k] <- paste(notes[k],"unresolved negative LR")
    }
  }
  valid <- ok & is.finite(LR) & LR>=0 & lp>=ll0-1e-7
  covered <- ifelse(valid,LR<=critical,NA)
  if (pilot) {
    stopifnot(all(valid),all(covered==(pchisq(LR,1)<=.95)))
    # Recompute constrained totals with the archived R implementation.
    difference <- vapply(fit,function(a) abs(a$ll+n*original(a$p)$nll),0.0)
    stopifnot(max(difference)<1e-7)
  } else difference <- 0
  list(lp=lp,LR=LR,valid=valid,covered=covered,converged=vapply(fit,"[[",TRUE,"ok"),
       attempts=attempts,notes=notes,initial=initial,corrected=corrected,
       gradient=gradient,residual=residual,timings=timings,
       below=vapply(fit,function(z) isTRUE(z$p[1]<=-.5),TRUE),
       full_gradient=if (changed) max(abs(original(mle)$grad)) else NA_real_,
       full=c(mle[1:2],exp(mle[3]),ll),refit=refit,changed=changed,delta=delta,
       cross_error=max(difference))
}

collect_batch <- function(d,idx,rows,target,pilot) {
  active <- if (is.finite(target$period)) 1:5 else 1:4
  stopifnot(length(rows)==length(idx), all(vapply(rows,function(z) is.list(z) &&
            length(z$LR)==length(active),TRUE)))
  extract <- function(key) {
    x <- t(vapply(rows,"[[",rows[[1]][[key]],key))
    colnames(x) <- targets[active]
    x
  }
  info <- d[idx,c("simulation_id","cell","id","n","gamma0","mu0","sigma0",
                  "gamma","mu","sigma","loglik_mle","loglik_null","convergence")]
  info$return_level <- target$q[1]
  info$return_period <- target$period
  info$refits <- vapply(rows,"[[",0L,"refit")
  info$updated <- vapply(rows,"[[",TRUE,"changed")
  if (any(info$updated)) {
    combined <- t(vapply(rows,"[[",numeric(4),"full"))
    info[info$updated,c("gamma","mu","sigma","loglik_mle")] <- combined[info$updated,,drop=FALSE]
  }
  core <- c("lp","LR","valid","covered","converged","attempts","notes","initial","corrected","below")
  data <- setNames(lapply(core,extract),core)
  # Keep a rectangular archive. Structural NAs are distinct from failed fits.
  if (length(active)<length(targets))
    data <- lapply(data,function(x) cbind(x,return_period=NA))
  stats <- data.frame(cell=info$cell[1],target=targets[active],
                      max_gradient=apply(extract("gradient"),2,max,na.rm=TRUE),
                      max_residual=apply(extract("residual"),2,max,na.rm=TRUE),
                      replay_delta=max(vapply(rows,"[[",0.0,"delta")),
                      cross_error=max(vapply(rows,"[[",0.0,"cross_error")))
  if (pilot) {
    # Leave out the first ID, which also runs an independent nlminb check.
    stats$ms_per_fit <- 1000*colMeans(extract("timings")[info$id!=1L,,drop=FALSE])
  }
  list(info=info,data=data,stats=stats)
}
