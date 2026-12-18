source(file.path(scripts,"statistics.R"),local=TRUE)
source(file.path(scripts,"plots.R"),local=TRUE)
theory <- study$theory
directions <- study$directions
stopifnot(nrow(directions)==100L, max(abs(rowSums(directions^2)-1))<1e-12,
          identical(study$shown,1:6))
results <- lapply(seq_len(nrow(design)),function(j) {
  f <- fits[fits$cell==j, ]
  stopifnot(all(f$gamma0==design$gamma0[j]), all(f$n==design$n[j]))
  summarize_cell(f,theory[[shape_key(design$gamma0[j])]])
})
checks <- do.call(rbind,lapply(results,"[[","diagnostic"))
write.csv(checks,file.path(diagnostics,"mle.csv"),row.names=FALSE)
for (i in seq_along(sizes)) {
  tab <- make_table(results[design$n==sizes[i]])
  write_table(tab,file.path(tables,sprintf("Table_%d_n%d.csv",i,sizes[i])))
}
index <- which(design$gamma0==0)
shown <- directions[study$shown,,drop=FALSE]
marginals <- lapply(results[index],function(r) {
  z <- r$standardized
  as.list(z[!is.na(z$D2),3:6])
})
projections <- lapply(results[index],function(r)
  lapply(seq_len(nrow(shown)),function(j) project_T(r$T,shown[j,],theory[["0.00"]]$Sigma)))
fig <- function(name) file.path(figures,name)
do.call(render,c(list(stem=fig("Figure_1_marginal_distance")),qq_page(marginals)))
do.call(render,c(list(stem=fig("Figure_2_projections")),qq_page(projections,shown)))
