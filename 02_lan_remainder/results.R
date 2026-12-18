# Reconstruct the signed error using the information at each true shape.
d <- readRDS(file.path(data_dir,"lan.rds"))
stopifnot(identical(d$simulation_id,fits$simulation_id), all(is.finite(d$remainder)))
d$n <- fits$n
d$gamma0 <- fits$gamma0
summaries <- lapply(seq_len(nrow(design)),function(j) {
  keep <- fits$cell==j
  g <- design$gamma0[j]
  n <- design$n[j]
  h <- sqrt(n)*sweep(as.matrix(fits[keep,parameters]),2,truth(g),"-")
  S <- as.matrix(d[keep,paste0("S_",parameters)])
  I <- study$theory[[shape_key(g)]]$I
  actual <- fits$loglik_mle[keep]-fits$loglik_null[keep]
  linear <- rowSums(h*S)
  quadratic <- -.5*rowSums((h%*%I)*h)
  R <- d$remainder[keep]
  stopifnot(length(R)==reps,max(abs(actual-linear-quadratic-R))<1e-10)
  data.frame(gamma0=g,n=n,valid=length(R),mean_R=mean(R),median_R=median(R),
             median_abs_R=median(abs(R)),q95_abs_R=unname(quantile(abs(R),.95)),
             prob_abs_gt_0.1=mean(abs(R)>.1),prob_abs_gt_0.5=mean(abs(R)>.5),
             prob_abs_gt_1.0=mean(abs(R)>1))
})
write.csv(do.call(rbind,summaries),file.path(diagnostics,"summary_all.csv"),row.names=FALSE)
source(file.path(scripts,"plot.R"),local=TRUE)
