#!/usr/bin/env Rscript
options(warn=1,stringsAsFactors=FALSE)
for(f in c("engine","models","warp","study","adjust","summary","scheduler"))
  source(file.path("R",paste0(f,".R")))
args <- commandArgs(TRUE)
if(!length(args)) stop("Usage in README.md")
mode <- args[1]
profile <- Sys.getenv("PROFILE","production")
stopifnot(profile%in%c("production","pilot","smoke"))
run <- Sys.getenv("RUN",paste0("study_",profile))
stopifnot(grepl("^[[:alnum:]][[:alnum:]_-]{0,59}$",run))
out <- file.path("results",run)
if(mode=="design") {
  dir.create("results",showWarnings=FALSE)
  write.csv(study_design(),"results/design.csv",row.names=FALSE)
  write.csv(model_catalog(),"results/catalog.csv",row.names=FALSE)
  print(table(study_design()$family))
  quit(status=0)
}
if(mode=="local") {
  stopifnot(profile!="production")
  workers <- if(length(args)>1L) as.integer(args[2]) else 2L
  nodes <- if(length(args)>2L) as.integer(args[3]) else 1L
  stopifnot(nodes>=1,workers>=1)
  prepare(out,profile,nodes,workers)
  if(!file.exists(file.path(out,"plan.rds"))) {
    for(i in 0:(nodes-1L)) benchmark(out,i)
    make_plan(out)
  }
  ok <- TRUE
  for(ph in c("simulate","reduce")) for(i in 0:(nodes-1L)) ok <- dispatch(out,i,ph) && ok
  if(!report(out) || !ok) quit(status=75L)
} else if(mode=="prepare") {
  prepare(out,profile,as.integer(Sys.getenv("SLURM_NTASKS")),as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
} else if(mode=="plan") {
  make_plan(out)
} else if(mode%in%c("benchmark","simulate","reduce")) {
  rank <- as.integer(Sys.getenv("SLURM_PROCID"))
  if(mode=="benchmark") benchmark(out,rank) else if(!dispatch(out,rank,mode)) quit(status=75L)
} else if(mode=="report") {
  if(!report(out)) quit(status=75L)
} else if(mode=="replay") {
  load_engine()
  f <- file.path(out,"plan.rds"); p <- readRDS(f)
  stopifnot(identical(p$s$files,tools::md5sum(study_files)),identical(p$s$version,R.version.string))
  ijr <- as.integer(args[2:4])
  j <- subset(p$jobs,id==ijr[1] & grid==ijr[2] & first<=ijr[3] & last>=ijr[3])
  stopifnot(nrow(j)==1L)
  z <- get_piece(out,j,unname(tools::md5sum(f)))
  stopifnot(!is.null(z))
  j$first <- j$last <- ijr[3]
  test <- simulation_piece(p$d[j$id,],j,p$cfg)
  k <- match(ijr[3],z$rep); v <- test$x[1,]; ref <- z$x[k,names(v)]
  stopifnot(!nzchar(test$error),isTRUE(all.equal(v,ref,tolerance=1e-10)))
  print(v)
} else stop("Unknown mode")
