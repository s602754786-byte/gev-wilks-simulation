# Empirical coverage by inversion at the true target, one restriction at a time.
source("R/profile.R",local=TRUE)
saved <- readRDS(file.path(data_dir,"profiles.rds"))
stopifnot(identical(saved$simulation_id,fits$simulation_id))
p <- saved$data
confidence <- .95
cutoff <- qchisq(confidence,df=1)
d <- fits
d$mu0 <- 0
d$sigma0 <- 1
truths <- lapply(shapes,target_values)
d$return_level <- vapply(truths,function(t) t$q[1],0.0)[match(d$gamma0,shapes)]
d$return_period <- vapply(truths,"[[",0.0,"period")[match(d$gamma0,shapes)]
for (obj in p) stopifnot(nrow(obj)==nrow(d),identical(colnames(obj),targets))
raw <- 2*(d$loglik_mle-p$lp)
stopifnot(all(p$converged[p$valid]),all(is.finite(raw[p$valid])),
          all((p$lp-d$loglik_null)[p$valid]>=-1e-7),
          all(raw[p$valid & !p$corrected]>=0),
          all(abs(raw[p$corrected])<=512*.Machine$double.eps*
                (1+abs(d$loglik_mle[row(raw)[p$corrected]]))))
raw[p$corrected] <- 0
covered <- raw<=cutoff
covered[!p$valid] <- NA
stopifnot(all(covered[p$valid]==(pchisq(raw[p$valid],df=1)<=confidence)))

# Independently verify the true quantile and period against the GEV cdf.
truth <- unique(d[c("gamma0","mu0","sigma0","return_level","return_period")])
stopifnot(nrow(truth)==6L)
survival <- function(z,g) {
  w <- if (g==0) z else log1p(g*z)/g
  -expm1(-exp(-w))
}
stopifnot(max(abs(mapply(survival,truth$return_level,truth$gamma0)-.01))<1e-12,
          max(abs(mapply(survival,3,truth$gamma0)*truth$return_period-1))<1e-12)
names(truth) <- c("Shape","Location","Scale","Return Level (0.99)","Return Period (z = 3)")
write.csv(truth,file.path(tables,"True_values.csv"),row.names=FALSE)
stats <- do.call(rbind,lapply(seq_len(nrow(design)),function(j) {
  rows <- d$cell==j
  m <- colSums(p$valid[rows,,drop=FALSE])
  hits <- colSums(covered[rows,,drop=FALSE],na.rm=TRUE)
  half <- qnorm(.975)*sqrt(confidence*(1-confidence)/m)
  data.frame(cell=j,gamma0=design$gamma0[j],n=design$n[j],target=targets,
             planned=sum(rows),valid=m,failed=sum(rows)-m,failure_pct=100*(1-m/sum(rows)),
             covered=hits,coverage_pct=100*hits/m,mc_low_pct=100*(confidence-half),
             mc_high_pct=100*(confidence+half),
             retried=colSums(p$attempts[rows,,drop=FALSE]>1),
             attempts=colSums(p$attempts[rows,,drop=FALSE]),
             nonconverged=colSums(!p$converged[rows,,drop=FALSE]),
             negative_initial=colSums(!is.na(p$initial[rows,,drop=FALSE])),
             corrected=colSums(p$corrected[rows,,drop=FALSE]),
             shape_le_minus_half=colSums(p$below[rows,,drop=FALSE]),row.names=NULL)
}))
idx <- match(paste(stats$cell,stats$target),paste(saved$audit$cell,saved$audit$target))
stopifnot(!anyNA(idx))
stats <- cbind(stats,saved$audit[idx,c("max_gradient","max_residual","replay_delta")])
write.csv(stats,file.path(diagnostics,"optimization_diagnostics.csv"),row.names=FALSE)

samples <- unique(design$n)
headers <- c("Shape γ₀","Shape","Location","Scale","Return Level","Return Period")
for (i in seq_along(samples)) {
  entry <- stats[stats$n==samples[i],]
  rates <- matrix(entry$coverage_pct,ncol=5,byrow=TRUE)
  fmt <- function(v) ifelse(is.finite(v),sprintf("%.2f%%",v),"NA")
  tab <- data.frame(c(sprintf("%.2f",truth$Shape),"Theoretical"),
                    apply(rbind(rates,rep(100*confidence,5)),2,fmt))
  names(tab) <- headers
  path <- file.path(tables,sprintf("Table_%d_coverage_n%d.csv",i,samples[i]))
  write_table(tab,path)
}
