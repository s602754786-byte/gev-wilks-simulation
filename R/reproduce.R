source("R/gev.R")
source("R/theme.R")

experiments <- c("01_mle_normality","02_lan_remainder",
                 "03_lrt_chi_square","04_profile_likelihood")

selection <- function(args) {
  if (!length(args) || identical(args,"all")) return(seq_along(experiments))
  if (length(args)!=1L || !args %in% sprintf("%02d",seq_along(experiments)))
    stop("Supply all, 01, 02, 03 or 04.")
  as.integer(args)
}

write_table <- function(tab,path) {
  write.csv(tab,path,row.names=FALSE,fileEncoding="UTF-8")
  checked <- read.csv(path,colClasses="character",check.names=FALSE,fileEncoding="UTF-8")
  stopifnot(identical(names(checked),names(tab)),all(as.matrix(checked)==as.matrix(tab)))
}

reproduce <- function(which_experiments,root="runs/rebuilt",data_dir="data") {
  diagnostics <- file.path(root,"diagnostics")
  dir.create(diagnostics,recursive=TRUE,showWarnings=FALSE)
  study <- readRDS(file.path(data_dir,"study.rds"))
  fits <- study$fits
  reps <- study$reps
  if (data_dir=="data") stopifnot(reps==5000L,study$seed==637201L)
  stopifnot(!anyDuplicated(fits$simulation_id),!anyDuplicated(fits[c("cell","id")]),
            all(fits$n==design$n[fits$cell]),all(fits$gamma0==design$gamma0[fits$cell]),
            all(fits$simulation_id==(fits$cell-1L)*reps+fits$id),
            all(fits$status=="ok"),all(fits$sigma>0),all(fits$gradient<=1e-5),
            all(is.finite(fits$loglik_mle)),all(is.finite(fits$loglik_null)),
            all(fits$loglik_mle>=fits$loglik_null))
  for (i in which_experiments) {
    folder <- experiments[i]
    stopifnot(all(tabulate(fits$cell,nbins=nrow(design))==reps))
    figures <- tables <- file.path(root,folder)
    dir.create(figures,recursive=TRUE,showWarnings=FALSE)
    scripts <- folder
    message("Rebuilding ",folder)
    analysis <- new.env(parent=environment())
    # Experiments 01 and 02 require finite information. Their archived
    # sample IDs are a prefix of those used for likelihood inference.
    if (i %in% 1:2) {
      analysis$shapes <- regular_shapes
      analysis$design <- design[regular,]
      analysis$fits <- fits[regular[fits$cell],]
      analysis$cells_at <- function(n) cells_at(n,regular_shapes)
    }
    source(file.path(scripts,"results.R"),local=analysis)
  }
}

if (sys.nframe()==0L) reproduce(selection(commandArgs(trailingOnly=TRUE)))
