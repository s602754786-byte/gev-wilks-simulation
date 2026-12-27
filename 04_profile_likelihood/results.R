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
applicable <- matrix(TRUE,nrow(d),length(targets),dimnames=list(NULL,targets))
applicable[,"return_period"] <- is.finite(d$return_period)
stopifnot(all(is.na(p$valid)==!applicable),all(p$valid[applicable]),
          all(p$converged[applicable]),all(is.na(p$lp)==!applicable))
raw <- 2*(d$loglik_mle-p$lp)
stopifnot(all(is.finite(raw[applicable])),all((p$lp-d$loglik_null)[applicable]>=-1e-7))
adjusted <- which(p$corrected,arr.ind=TRUE)
if (nrow(adjusted)) {
  stopifnot(all(abs(raw[adjusted])<=512*.Machine$double.eps*
                (1+abs(d$loglik_mle[adjusted[,1]]))))
  raw[adjusted] <- 0
}
stopifnot(all(raw[applicable]>=0))
covered <- raw<=cutoff
stopifnot(all(covered[applicable]==(pchisq(raw[applicable],df=1)<=confidence)))

# Independently verify the true quantile and period against the GEV cdf.
truth <- unique(d[c("gamma0","mu0","sigma0","return_level","return_period")])
truth <- truth[match(shapes,truth$gamma0),]
stopifnot(identical(truth$gamma0,shapes))
survival <- function(z,g) {
  if (g<0 && 1+g*z<=0) return(0)
  w <- if (g==0) z else log1p(g*z)/g
  -expm1(-exp(-w))
}
stopifnot(max(abs(mapply(survival,truth$return_level,truth$gamma0)-.01))<1e-12,
          max(abs(mapply(survival,threshold,truth$gamma0)-1/truth$return_period))<1e-12)
names(truth) <- c("Shape","Location","Scale","Return Level (0.99)","Return Period (z = 3)")
write.csv(truth,file.path(tables,"True_values.csv"),row.names=FALSE)
stats <- do.call(rbind,lapply(seq_len(nrow(design)),function(j) {
  rows <- d$cell==j
  active <- applicable[which(rows)[1],]
  m <- colSums(p$valid[rows,,drop=FALSE],na.rm=TRUE)
  planned <- as.integer(active)*sum(rows)
  denom <- ifelse(active,m,NA_real_)
  hits <- colSums(covered[rows,,drop=FALSE],na.rm=TRUE)
  half <- qnorm(.975)*sqrt(confidence*(1-confidence)/denom)
  count <- function(z) colSums(z[rows,,drop=FALSE],na.rm=TRUE)
  data.frame(cell=j,gamma0=design$gamma0[j],n=design$n[j],target=targets,
             applicable=active,planned=planned,valid=m,failed=planned-m,
             failure_pct=ifelse(active,100*(planned-m)/planned,NA_real_),
             covered=ifelse(active,hits,NA),coverage_pct=100*hits/denom,
             mc_low_pct=100*(confidence-half),mc_high_pct=100*(confidence+half),
             retried=count(p$attempts>1),attempts=count(p$attempts),
             nonconverged=count(!p$converged),negative_initial=count(!is.na(p$initial)),
             corrected=count(p$corrected),shape_le_minus_half=count(p$below),row.names=NULL)
}))
idx <- match(paste(stats$cell,stats$target),paste(saved$audit$cell,saved$audit$target))
stopifnot(all(is.na(idx)==!stats$applicable))
stats <- cbind(stats,saved$audit[idx,c("max_gradient","max_residual","replay_delta")])
write.csv(stats,file.path(diagnostics,"optimization_diagnostics.csv"),row.names=FALSE)

samples <- unique(design$n)
headers <- c("Shape γ₀","Shape","Location","Scale","Return Level","Return Period")
for (i in seq_along(samples)) {
  entry <- stats[stats$n==samples[i],]
  entry <- entry[order(match(entry$gamma0,shapes),match(entry$target,targets)),]
  rates <- matrix(entry$coverage_pct,ncol=5,byrow=TRUE)
  fmt <- function(v) ifelse(is.finite(v),sprintf("%.2f%%",v),"N/A")
  tab <- data.frame(c(sprintf("%.2f",truth$Shape),"Theoretical"),
                    apply(rbind(rates,rep(100*confidence,5)),2,fmt))
  names(tab) <- headers
  path <- file.path(tables,sprintf("Table_%d_coverage_n%d.csv",i,samples[i]))
  write_table(tab,path)
}
