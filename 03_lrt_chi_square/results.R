source(file.path(scripts,"plots.R"),local=TRUE)
lr <- 2*(fits$loglik_mle-fits$loglik_null)
stopifnot(all(is.finite(lr)),all(lr>=0))
groups <- split(lr,factor(fits$cell,levels=seq_len(nrow(design))))
panels <- lapply(groups,qq_data)
axis_max <- 2*ceiling((max(unlist(panels,use.names=FALSE))+.6)/2)
cutoff <- qchisq(.95,df=3)
hits <- vapply(groups,function(z) sum(z>cutoff),integer(1))
stopifnot(all(hits==vapply(groups,function(z) sum(pchisq(z,3,lower.tail=FALSE)<.05),integer(1))))
checks <- data.frame(design,valid=lengths(groups),failed=reps-lengths(groups),
                     negative=vapply(groups,function(z) sum(z<0),integer(1)),exceeded=hits)
write.csv(checks,file.path(diagnostics,"lrt.csv"),row.names=FALSE)
for (i in seq_along(sizes)) {
  n <- sizes[i]
  rows <- which(design$n==n)
  stopifnot(identical(design$gamma0[rows],shapes))
  rates <- hits[rows]/lengths(groups)[rows]
  tab <- data.frame("Shape parameter γ₀"=c(sprintf("%.2f",shapes),"Theoretical"),
                    "LR > 7.8147"=sprintf("%.2f%%",100*c(rates,.05)),check.names=FALSE)
  write_table(tab,file.path(tables,sprintf("Table_%d_LRT_n%d.csv",i,n)))
  stem <- file.path(figures,sprintf("Figure_%d_LRT_n%d",i,n))
  render(stem,11.35,8.96,draw_qq(panels[rows],n,shapes,axis_max))
}
