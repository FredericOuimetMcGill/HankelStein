# One Slurm allocation. One PSOCK pool per host, using only local sockets.
now_s <- function() as.numeric(Sys.time())
save_atomic <- function(object,path) {
  temp <- paste0(path,".",Sys.getpid(),".partial")
  saveRDS(object,temp,version=3L,compress="gzip")
  if(!file.rename(temp,path)) stop("Cannot commit ",path)
}
study_files <- c("R/engine.R","R/ebner.R","R/adjust.R","src/wide.c","R/models.R","R/warp.R","R/study.R","R/summary.R",
                 "R/scheduler.R","run.R","src/engine.c","build.sh","job_script.sh",
                 "batchtools.slurm.tmpl")
prepare <- function(out,profile,nodes,workers) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  for(s in c("timing","parts","summaries")) dir.create(file.path(out,s),showWarnings=FALSE)
  stamp <- list(profile=profile,nodes=nodes,workers=workers,version=R.version.string,
                platform=R.version$platform,files=tools::md5sum(study_files))
  stopifnot(!anyNA(stamp$files))
  f <- file.path(out,"manifest.rds")
  if(file.exists(f)) {
    if(!identical(stamp,readRDS(f))) stop("Configuration or source changed. Use a fresh directory")
  } else {
    if(file.exists(file.path(out,"plan.rds"))) stop("Missing manifest for existing plan")
    save_atomic(stamp,f)
    writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
    write.csv(model_catalog(),file.path(out,"models.csv"),row.names=FALSE)
    write.csv(study_design(profile),file.path(out,"design.csv"),row.names=FALSE)
  }
  invisible(stamp)
}
# Independent point timings cover the slowest shape, m and sample-size strata.
# The pilot never contributes observations or inferred effect sizes to the plan.
clock_worker <- function(slot,rank,workers,profile) {
  cfg <- settings(profile)
  i <- rank*workers+slot-1L
  rng4(2000000L+i)
  # Different rank offsets balance the small/large pairings.
  probe <- function(m,n,a,k) {
    g <- make_nodes(m,cfg$L)
    fun <- function() evaluate_at(fit_wishart(rWishart(n,2*a,diag(m)/2),FALSE),g)
    fun()
    t0 <- now_s()
    for(b in seq_len(k)) fun()
    data.frame(rank=rank,slot=slot,m=m,n=n,alpha=a,seconds=max(1e-6,now_s()-t0)/k)
  }
  # Trigger byte compilation before taking timings.
  g <- make_nodes(3L,8L)
  f <- fit_wishart(rWishart(4L,10,diag(3)))
  stopifnot(max(abs(four_parts(f,g,TRUE)$sq-four_parts(f,g,FALSE)$sq))<1e-8)
  for(j in 1:3) evaluate_at(f,g)
  if(profile!="production") return(rbind(probe(2L,25L,4,4L),probe(3L,25L,5,4L)))
  z <- expand.grid(m=2:3,n=c(10L,25L,42L,50L,100L,250L,500L),a=1:4)
  do.call(rbind,lapply(c(0L,17L,33L),function(off) {
    row <- z[(i+off)%%nrow(z)+1L,]
    m <- row$m
    probe(m,row$n,c(m-.495,m+2,50,100*row$n)[row$a],max(25L,as.integer(3000/row$n)))
  }))
}
init_worker <- function(wd,require_wide) {
  setwd(wd)
  for(f in c("engine","models","warp","study","adjust","summary","scheduler"))
    source(file.path("R",paste0(f,".R")))
  load_engine()
  if(require_wide && !is.loaded("csda_wide")) stop("Production requires the GMP fallback")
  TRUE
}
pool <- function(out,rank,workers,fun) {
  con <- parallel::makePSOCKcluster(workers,outfile=file.path(out,sprintf("workers-%02d.log",rank)),
                                  rscript_args="--vanilla",setup_timeout=600)
  on.exit(parallel::stopCluster(con))
  prod <- readRDS(file.path(out,"manifest.rds"))$profile=="production"
  invisible(parallel::clusterCall(con,init_worker,getwd(),prod))
  fun(con)
}
timing_path <- function(out,rank) file.path(out,"timing",sprintf("host%02d.rds",rank))
benchmark <- function(out,rank) {
  s <- readRDS(file.path(out,"manifest.rds"))
  x <- pool(out,rank,s$workers,function(con)
    parallel::parLapply(con,seq_len(s$workers),clock_worker,rank,s$workers,s$profile))
  x <- do.call(rbind,x)
  stopifnot(all(is.finite(x$seconds) & x$seconds>0))
  save_atomic(x,timing_path(out,rank))
}
# Conservative sizing charges the entire B budget even on paths that cut early.
# Take a high within-(m,n) quantile across shapes; no outcome-based extension.
make_plan <- function(out) {
  path <- file.path(out,"plan.rds")
  if(file.exists(path)) return(invisible(readRDS(path)))
  s <- readRDS(file.path(out,"manifest.rds"))
  cfg <- settings(s$profile); d <- study_design(s$profile)
  h <- do.call(rbind,lapply(0:(s$nodes-1L),function(i) readRDS(timing_path(out,i))))
  write.csv(h,file.path(out,"timing.csv"),row.names=FALSE)
  key <- function(m,n) paste(m,n,sep="_")
  stratum <- key(h$m,h$n)
  costs <- tapply(h$seconds,stratum,quantile,.75)
  rel <- tapply(h$seconds/ave(h$seconds,stratum,FUN=median),h$rank,median)
  per <- as.numeric(costs[key(d$m,d$n)])
  if(s$profile!="production") per <- as.numeric(tapply(h$seconds,h$m,median)[as.character(d$m)])*d$n/25
  stopifnot(all(is.finite(per)),all(is.finite(rel)),length(rel)==s$nodes)
  # Each unit adds 100 trials/grid per alternative and 300 per null.
  # Test robustness under stress at the basic alternative count.
  cost <- per*(cfg$B+1)*1.12
  w <- ifelse(d$family=="null",3L,1L)
  block <- cfg$unit*w
  extra <- ifelse(d$sensitivity,cfg$diag*6.5,0)
  unit <- sum(cost*(block+extra))*cfg$G
  left <- as.numeric(Sys.getenv("SAMPLE_END","Inf"))-now_s()
  if(s$profile=="production" && !is.finite(left)) stop("A production plan requires a Slurm deadline")
  target <- min(78*3600,left*.88)
  capacity <- target*s$workers*sum(1/rel)
  multiple <- if(s$profile=="production") min(20L,as.integer(floor(capacity/unit))) else 1L
  if(multiple<1L) stop("Even one balanced unit exceeds available budget. No simulation started.")
  cfg$n_diag <- multiple*cfg$diag
  d$per_grid <- as.integer(block*multiple)
  d$reps <- cfg$G*d$per_grid
  # Contiguous chunks of each grid, with smaller pieces for sensitivity trials.
  by_case <- lapply(seq_len(nrow(d)),function(i) {
    chunk <- min(d$per_grid[i],max(1L,as.integer(floor(1500/cost[i]))))
    step <- function(lo,hi,size) if(lo>hi) integer() else seq.int(lo,hi,by=size)
    k <- if(d$sensitivity[i]) cfg$n_diag else 0L
    start <- c(step(1L,k,max(1L,chunk%/%8L)),step(k+1L,d$per_grid[i],chunk))
    end <- c(start[-1]-1L,d$per_grid[i])
    data.frame(id=i,grid=rep(seq_len(cfg$G),each=length(start)),
               first=start,last=end,cost=cost[i]*(end-start+1)*(1+6.5*(start<=k)))
  })
  jobs <- do.call(rbind,by_case)
  jobs <- jobs[order(-jobs$cost),]
  rownames(jobs) <- NULL
  loads <- numeric(s$nodes); at <- integer(nrow(jobs))
  for(j in seq_len(nrow(jobs))) {
    k <- which.min(loads+rel*jobs$cost[j])
    loads[k] <- loads[k]+rel[k]*jobs$cost[j]
    at[j] <- k-1L
  }
  jobs$rank <- at
  jobs$job <- seq_len(nrow(jobs))
  forecast <- max(loads)/s$workers
  if(s$profile=="production" && forecast>left*.94) stop("Node imbalance exceeds reserve")
  stopifnot(sum(jobs$last-jobs$first+1)==sum(d$reps))
  for(i in d$id) dir.create(file.path(out,"parts",sprintf("%04d",i)),showWarnings=FALSE)
  p <- list(cfg=cfg,d=d,jobs=jobs,s=s,cost=cost,relative=rel)
  write.csv(d,file.path(out,"allocation.csv"),row.names=FALSE)
  write.csv(jobs,file.path(out,"batches.csv"),row.names=FALSE)
  brief <- data.frame(profile=s$profile,nodes=s$nodes,workers=s$workers,settings=nrow(d),
      trials=sum(d$reps),B=cfg$B,L=cfg$L,G=cfg$G,multiplier=multiple,
      max_primary_boot=sum(as.double(d$reps))*cfg$B,files=nrow(jobs),
      predicted_sampling_hours=forecast/3600)
  print(brief)
  write.csv(brief,file.path(out,"workload.csv"),row.names=FALSE)
  save_atomic(p,path)
  invisible(p)
}
part_path <- function(out,j) file.path(out,"parts",sprintf("%04d",j$id),sprintf("%07d.rds",j$job))
get_piece <- function(out,j,tag) {
  f <- part_path(out,j)
  if(!file.exists(f)) return(NULL)
  z <- tryCatch(readRDS(f),error=function(e) NULL)
  if(!is.list(z) || !identical(z$tag,tag) || !identical(z$id,j$id) ||
     !identical(z$grid,j$grid) || !identical(z$rep,seq.int(j$first,j$last)) ||
     !is.matrix(z$x) || nrow(z$x)!=length(z$rep) || length(z$error)!=length(z$rep)) return(NULL)
  z
}
# Dynamic scheduling within host; stop between pieces. A killed process leaves
# a .partial file that is never accepted as a complete result.
dispatch <- function(out,rank,phase) {
  planfile <- file.path(out,"plan.rds")
  p <- readRDS(planfile)
  tag <- unname(tools::md5sum(planfile))
  d <- p$d; jobs <- p$jobs
  if(phase=="simulate") {
    mine <- jobs[jobs$rank==rank,,drop=FALSE]
    mine$cost <- mine$cost*p$relative[rank+1L]
    todo <- split(mine,seq_len(nrow(mine)))
  } else {
    ids <- d$id[(d$id-1L)%%p$s$nodes==rank]
    by_id <- split(jobs,jobs$id)
    todo <- by_id[as.character(ids)]
  }
  if(!length(todo)) return(TRUE)
  deadline <- as.numeric(Sys.getenv(if(phase=="simulate") "SAMPLE_END" else "REDUCE_END","Inf"))
  cfg <- p$cfg
  result <- pool(out,rank,p$s$workers,function(con) {
    parallel::clusterExport(con,c("out","tag","d","cfg","deadline","phase"),envir=environment())
    parallel::parLapplyLB(con,todo,worker_job,chunk.size=1L)
  })
  all(unlist(result))
}
worker_job <- function(j) {
  if(now_s()>=deadline) return(FALSE)
  case <- d[j$id[1],]
  if(phase=="simulate") {
    if(!is.null(get_piece(out,j,tag))) return(TRUE)
    if(now_s()+1.20*j$cost[1]+10>=deadline) return(FALSE)
    z <- simulation_piece(case,j,cfg); z$tag <- tag
    save_atomic(z,part_path(out,j))
    return(TRUE)
  }
  reduce_case(out,j,case,cfg,tag)
}
