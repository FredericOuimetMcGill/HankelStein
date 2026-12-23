# Make a short set of review tables from the latest *completed* cluster run.
# Run from CSDA/: Rscript R/postprocess.R results/study_production
args <- commandArgs(TRUE)
root <- if(length(args)) args[1] else "results/study_production"
status <- readLines(file.path(root,"LATEST.txt"),warn=FALSE)[1L]
stopifnot(grepl("^report-[[:alnum:]]+$",status))
folder <- file.path(root,status)
read_table <- function(key) read.csv(file.path(folder,paste0(key,".csv")))
z <- read_table("completion")
if(!all(z$complete) || anyNA(z$complete) || any(z$planned!=z$attempted) || any(z$invalid!=0))
  stop("Review completion and error records. Incomplete settings cannot enter the review tables")
plan <- readRDS(file.path(root,"plan.rds"))
if(!all(file.exists(file.path(root,"parts",sprintf("%04d",plan$jobs$id),
                               sprintf("%07d.rds",plan$jobs$job)))))
  stop("A checkpoint is missing. Re-run the reduction first.")
r <- read_table("rates"); q <- read_table("pairs"); a <- read_table("adjusted")
s <- read_table("sensitivity"); f <- read_table("fit")
method <- c("HS","direct","laplace","moment")
n <- nrow(z); level_count <- if(plan$cfg$B<99) 1L else 3L
stopifnot(nrow(r)==4*n*level_count,nrow(q)==6*n*level_count,
          nrow(a)==6*sum(z$family%in%c("alternative","local")),
          !anyDuplicated(r[c("id","method","level")]),!anyDuplicated(f$id))
profile <- toupper(plan$s$profile)
write_review <- function(x,key) write.csv(x,file.path(folder,paste0("review_",key,".csv")),row.names=FALSE)
# Record the eligibility denominator before comparing power.
qc <- subset(q,level==.05 & family%in%c("alternative","local"))
match_key <- function(x) with(x,paste(id,method,other,sep="/"))
i <- match(match_key(qc),match_key(a))
stopifnot(!anyNA(i))
qc <- cbind(qc,adjusted_difference=a$difference[i],adjusted_se=a$mcse[i],
            adjusted_status=a$status[i])
qc$comparison <- ifelse(!qc$matched_sizes,"check size",ifelse(
  qc$holm<=.05 & abs(qc$difference)>=.02,ifelse(qc$difference>0,"first","second"),"unresolved"))
write_review(qc,"power")
nulls <- subset(r,family=="null")
out <- do.call(rbind,lapply(split(nulls,list(nulls$method,nulls$level),drop=TRUE),function(d)
  data.frame(method=d$method[1],level=d$level[1],total=nrow(d),within=sum(d$status=="within"),
             liberal=sum(d$status=="liberal"),conservative=sum(d$status=="conservative"),
             unresolved=sum(d$status=="unresolved"),minimum=min(d$rate),maximum=max(d$rate))))
write_review(out,"size")
write_review(subset(nulls,status!="within"),"size_exceptions")
changes <- do.call(rbind,lapply(split(s,list(s$variant,s$method),drop=TRUE),function(d)
  data.frame(variant=d$variant[1],method=d$method[1],settings=nrow(d),median_flip=median(d$flips),
             worst_flip=max(d$flips),worst_id=d$id[which.max(d$flips)],median_change=median(d$difference))))
write_review(changes,"stability")
# Render actual results only. Profiles for testing are conspicuously labelled.
pdf(file.path(folder,"review.pdf"),width=9,height=6,useDingbats=FALSE)
par(mar=c(4.3,4.3,4,1),las=1,mgp=c(2.5,.7,0))
label <- function(x) paste(profile,x,sep="  /  ")
pal <- c("#98324D","#175879","#996208","#2A373D")
r5 <- subset(r,level==.05 & family=="null")
mat <- sapply(method,function(k) {
  d <- r5[r5$method==k,]; d$rate[order(d$id)]
})
lim <- 100*range(c(mat,.04,.06))
plot(1,type="n",xlim=c(.5,nrow(mat)+.5),ylim=lim,xlab="Null settings ordered by identifier",
     ylab="Rejections (%)",main=label("Calibration at 5%"))
rect(0,4,nrow(mat)+1,6,col="#E4EEEF",border=NA)
abline(h=5,lty=2,col="#4C6267")
matpoints(100*mat,pch=c(16,17,15,4),col=pal,cex=.68)
legend("topright",method,pch=c(16,17,15,4),col=pal,ncol=4,bty="n",cex=.85)
est <- read_table("estimation")
plot(100*est$rmse_alpha,100*est$rmse_prec_err,pch=19,col=ifelse(est$m==2,pal[1],pal[2]),
     main=label("Shape and precision estimation"),xlab="Shape RMSE (%)",ylab="Precision RMSE (%)")
legend("topleft",c("Order two","Order three"),pch=19,col=pal[1:2],bty="n")
par(mfrow=c(2,2),mar=c(4,4,2.4,.5),oma=c(1,1,2,0))
for(k in method) {
  dd <- subset(r,method==k & level==.05 & family%in%c("alternative","local"))
  plot(100*dd$rate,100*dd$mcse,pch=16,cex=.6,col=ifelse(dd$family=="local",pal[1],pal[2]),
       xlab="Rejections (%)",ylab="Grid MCSE (points)",main=k)
}
mtext(label("Power precision. Fixed alternatives in blue and local paths in red"),side=3,outer=TRUE)
invisible(dev.off())
writeLines(c(label("Review of the 5% comparisons"),
  "Each output rate is a fraction. Figures use percentages.",
  "The comparison column is a descriptive screen only.",
  "It requires both generating nulls within the size band, a Holm-adjusted test",
  "against a zero difference at 5%, and an absolute observed gap of at least .02.",
  "This does not test that a population gap exceeds .02. Inspect intervals,",
  "discordance, adjusted estimates and the separate stress results.",
  if(profile!="PRODUCTION") "Software check only. Do not use for scientific conclusions."),
  file.path(folder,"REVIEW.txt"))
cat("Review tables and plots written in",folder,"\n")
