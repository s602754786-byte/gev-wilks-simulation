source("R/reproduce.R")
source("R/profile.R")

save_atomic <- function(object,path) {
  staging <- tempfile(tmpdir=dirname(path))
  on.exit(unlink(staging))
  saveRDS(object,staging,compress="gzip")
  if (!file.rename(staging,path)) stop("Unable to save ",path)
}

# In each cell, IDs are positions in a sequence of L'Ecuyer substreams.
batch_seeds <- function(stream,n) {
  starts <- vector("list",n)
  for (i in seq_len(n)) {
    starts[[i]] <- stream
    stream <- parallel::nextRNGSubStream(stream)
  }
  list(starts=starts,next_seed=stream)
}

# Compute once per sample. Reuse the identical fitted vector and both totals.
fit_sample <- function(seed,g,n) {
  assign(".Random.seed",seed,envir=.GlobalEnv)
  x <- simulate_gev(n,g)
  fit <- fit_gev(x)
  if (fit$status!="ok") stop(fit$status," ",fit$notes)
  objective <- likelihood(x)
  fit$loglik_mle <- -n*objective(c(fit$gamma,fit$mu,log(fit$sigma)))$nll
  fit$loglik_null <- -n*objective(c(g,0,0))$nll
  if (!is.finite(fit$loglik_mle) || !is.finite(fit$loglik_null) ||
      fit$loglik_mle<fit$loglik_null) stop("Invalid likelihood ordering")
  S <- if (g > -0.5) colSums(gev_score(x,truth(g)))/sqrt(n)
  list(fit=fit,S=S)
}

fit_block <- function(cell,ids,starts,reps,workers,I) {
  g <- design$gamma0[cell]
  n <- design$n[cell]
  rows <- parallel::mclapply(seq_along(ids),function(i) {
    tryCatch(fit_sample(starts[[i]],g,n),
             error=function(e) stop("Cell ",cell,", replicate ",ids[i],": ",conditionMessage(e)))
  },mc.cores=workers,mc.set.seed=FALSE)
  check_workers(rows)
  columns <- lapply(names(rows[[1]]$fit),function(k)
    vapply(rows,function(z) z$fit[[k]],rows[[1]]$fit[[k]]))
  names(columns) <- names(rows[[1]]$fit)
  f <- data.frame(simulation_id=(cell-1L)*reps+ids,cell=cell,id=ids,n=n,gamma0=g,columns)
  if (!regular[cell]) return(list(fits=f,lan=NULL))
  S <- t(vapply(rows,"[[",numeric(3),"S"))
  h <- sqrt(n)*sweep(as.matrix(f[parameters]),2,truth(g),"-")
  remainder <- f$loglik_mle-f$loglik_null-rowSums(h*S)+.5*rowSums((h%*%I)*h)
  stopifnot(all(is.finite(remainder)))
  lan <- data.frame(simulation_id=f$simulation_id,S_gamma=S[,1],S_mu=S[,2],
                    S_sigma=S[,3],remainder=remainder)
  list(fits=f,lan=lan)
}

check_workers <- function(rows) {
  bad <- which(vapply(rows,function(z) is.null(z) || inherits(z,"try-error"),TRUE))
  if (length(bad)) stop("Incomplete batch. ",as.character(rows[[bad[1]]]))
}

profile_block <- function(f,starts,workers,pilot) {
  target <- target_values(f$gamma0[1])
  f$mu0 <- 0
  f$sigma0 <- 1
  f$convergence <- f$status
  ids <- seq_len(nrow(f))
  rows <- parallel::mclapply(ids,function(i) one_sample(f,i,starts[[i]],target,pilot),
                             mc.cores=workers,mc.set.seed=FALSE)
  check_workers(rows)
  block <- collect_batch(f,ids,rows,target,pilot)
  active <- if (is.finite(target$period)) 1:5 else 1:4
  valid <- block$data$valid[,active,drop=FALSE]
  if (!all(valid)) {
    bad <- which(rowSums(!valid)>0)
    stop("Review invalid profile at ID ",
         paste(f$simulation_id[bad],collapse=", "),". The batch was not committed.")
  }
  block$data$LR <- block$data$covered <- NULL
  idx <- which(block$info$updated)
  revised <- block$info[idx,c("simulation_id",parameters,"loglik_mle")]
  revised$gradient <- vapply(rows[idx],"[[",0.0,"full_gradient")
  list(data=block$data,stats=block$stats,revised=revised)
}

# Propagate a better full maximum to the common fit and signed LAN error.
# Scores at the truth and the observations are unchanged.
apply_refinements <- function(study,lan,blocks) {
  for (block in blocks) {
    r <- block$revised
    if (is.null(r) || !nrow(r)) next
    for (j in seq_len(nrow(r))) {
      i <- match(r$simulation_id[j],study$fits$simulation_id)
      b <- match(r$simulation_id[j],lan$simulation_id)
      f <- study$fits[i,]
      stopifnot(is.finite(i),r$loglik_mle[j]>=f$loglik_mle,
                all(c(r$gamma[j],r$mu[j],log(r$sigma[j]))>lower+1e-7),
                all(c(r$gamma[j],r$mu[j],log(r$sigma[j]))<upper-1e-7))
      cols <- c(parameters,"loglik_mle","gradient")
      study$fits[i,cols] <- r[j,cols]
      study$fits$notes[i] <- "Full fit refined after profile check"
      if (f$gamma0 <= -0.5) next
      stopifnot(is.finite(b))
      h <- sqrt(f$n)*(unlist(r[j,parameters])-truth(f$gamma0))
      S <- unlist(lan[b,paste0("S_",parameters)])
      I <- study$theory[[shape_key(f$gamma0)]]$I
      lan$remainder[b] <- r$loglik_mle[j]-f$loglik_null-sum(h*S)+.5*sum(h*(I%*%h))
    }
  }
  list(study=study,lan=lan)
}

run_batches <- function(cells,phase,setup,study,workers) {
  streams <- stream_starts(setup$seed)
  blocks <- list()
  for (cell in cells) {
    stream <- streams[[cell]]
    for (first in seq.int(1L,setup$reps,by=500L)) {
      ids <- seq.int(first,min(first+499L,setup$reps))
      seeds <- batch_seeds(stream,length(ids))
      stream <- seeds$next_seed
      key <- sprintf("%s_%02d_%04d.rds",phase,cell,first)
      path <- file.path(setup$cache,key)
      if (file.exists(path)) {
        block <- readRDS(path)
        stopifnot(identical(block$setup,setup),identical(block$key,key))
      } else {
        message(phase," cell ",cell,", replicates ",first,"-",max(ids))
        if (phase=="fits") {
          I <- if (regular[cell]) study$theory[[shape_key(design$gamma0[cell])]]$I
          value <- fit_block(cell,ids,seeds$starts,setup$reps,workers,I)
        } else {
          f <- study$fits[(cell-1L)*setup$reps+ids,]
          stopifnot(all(f$cell==cell),identical(f$id,ids))
          value <- profile_block(f,seeds$starts,workers,setup$pilot)
        }
        block <- list(key=key,setup=setup,value=value)
        save_atomic(block,path)
      }
      blocks[[key]] <- block$value
    }
  }
  blocks
}

combine_rows <- function(parts) {
  result <- do.call(rbind,unname(parts))
  result <- result[order(result$simulation_id),,drop=FALSE]
  rownames(result) <- NULL
  result
}

run_study <- function(selected,pilot,root,workers) {
  cache <- file.path(root,"checkpoints")
  data_dir <- file.path(root,"data")
  for (path in c(cache,data_dir)) dir.create(path,recursive=TRUE,showWarnings=FALSE)
  reps <- if (pilot) 48L else B
  seed <- if (pilot) 481706L else 637201L
  setup <- list(pilot=pilot,seed=seed,reps=reps,cache=cache,
                hashes=tools::md5sum(c("R/gev.R","R/profile.R",
                                       "R/simulate.R","R/derivatives.c")))
  stamp <- file.path(root,"settings.rds")
  if (file.exists(stamp)) {
    if (!identical(readRDS(stamp),setup)) stop("Run settings changed. Choose a new GEV_RUN_DIR.")
  } else save_atomic(setup,stamp)
  shared <- file.path(data_dir,"study.rds")
  score_file <- file.path(data_dir,"lan.rds")
  profile_file <- file.path(data_dir,"profiles.rds")
  if (file.exists(shared)) {
    study <- readRDS(shared)
    lan <- readRDS(score_file)
    stopifnot(study$seed==seed,study$reps==reps,
              identical(lan$simulation_id,study$fits$simulation_id[study$fits$gamma0 > -0.5]))
  } else {
    RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
    set.seed(764301L)
    v <- matrix(rnorm(300),ncol=3,byrow=TRUE,dimnames=list(NULL,parameters))
    study <- list(seed=seed,reps=reps,fits=NULL,
                  theory=setNames(lapply(regular_shapes,information),shape_key(regular_shapes)),
                  directions=v/sqrt(rowSums(v^2)),shown=1:6)
    missing <- seq_len(nrow(design))
    blocks <- run_batches(missing,"fits",setup,study,workers)
    study$fits <- combine_rows(lapply(blocks,"[[","fits"))
    lan <- combine_rows(lapply(blocks,"[[","lan"))
    stopifnot(identical(lan$simulation_id,study$fits$simulation_id[study$fits$gamma0 > -0.5]))
    save_atomic(lan,score_file)
    save_atomic(study,shared)
    unlink(file.path(cache,names(blocks)))
  }
  if (4L %in% selected && !file.exists(profile_file)) {
    compile_kernel()
    blocks <- run_batches(seq_len(nrow(design)),"profiles",setup,study,workers)
    updated <- apply_refinements(study,lan,blocks)
    study <- updated$study
    lan <- updated$lan
    save_atomic(lan,score_file)
    save_atomic(study,shared)
    keys <- names(blocks[[1]]$data)
    values <- lapply(keys,function(k) do.call(rbind,unname(lapply(blocks,function(b) b$data[[k]]))))
    names(values) <- keys
    stats <- do.call(rbind,lapply(blocks,"[[","stats"))
    audit <- aggregate(cbind(max_gradient,max_residual,replay_delta)~cell+target,stats,max)
    save_atomic(list(simulation_id=study$fits$simulation_id,data=values,audit=audit),profile_file)
    unlink(file.path(cache,names(blocks)))
  }
}

if (sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  pilot <- "--pilot" %in% args
  selected <- selection(setdiff(args,"--pilot"))
  workers <- as.integer(Sys.getenv("GEV_WORKERS","4"))
  if (.Platform$OS.type=="windows") workers <- 1L
  stopifnot(is.finite(workers),workers>=1L)
  root <- file.path(Sys.getenv("GEV_RUN_DIR","runs"),if (pilot) "pilot" else "full")
  message(if (pilot) "Pilot (48 samples per cell)" else "Full run (5,000 samples per cell)",
          " using ",workers," worker(s). Output directory ",root)
  run_study(selected,pilot,root,workers)
  reproduce(selected,root,file.path(root,"data"))
}
