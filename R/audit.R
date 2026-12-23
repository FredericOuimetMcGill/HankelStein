# From CSDA/ after bash build.sh. Optional args: cores, first case, last case.
source("R/engine.R"); load_engine()
source("R/warp.R")
if(file.exists("R/models.R")) source("R/models.R")
args <- commandArgs(TRUE)
w <- if(length(args)) as.integer(args[1]) else 2L
d <- warp_design()
ids <- if(length(args)>=3L) as.integer(args[2]):as.integer(args[3]) else d$id
dir.create("results/audit",recursive=TRUE,showWarnings=FALSE)
jobs <- expand.grid(grid=1:16,id=ids)
one <- function(j) {
  i <- jobs$id[j]; k <- jobs$grid[j]
  f <- sprintf("results/audit/panel-%02d-%02d.rds",i,k)
  if(!file.exists(f)) {
    p <- warp_panel(d[i,],k)
    saveRDS(p,paste0(f,".tmp"))
    stopifnot(file.rename(paste0(f,".tmp"),f))
  } else p <- readRDS(f)
  stopifnot(identical(p$case,d[i,]),p$grid==k,p$K==200,p$Q==100,p$L==64)
  warp_rows(p)
}
ans <- parallel::mclapply(seq_len(nrow(jobs)),one,mc.cores=w,mc.set.seed=FALSE,mc.preschedule=FALSE)
stopifnot(all(vapply(ans,is.data.frame,TRUE)))
if(length(ids)==nrow(d)) {
  tab <- do.call(rbind,ans)
  write.csv(tab,"results/warp_grids.csv",row.names=FALSE)
  write.csv(merge(d,warp_report(tab),by="id"),"results/warp.csv",row.names=FALSE)
  writeLines(capture.output(sessionInfo()),"results/warp_session.txt")
}
