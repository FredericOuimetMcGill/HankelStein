# Reanalysis of published aggregate Monte Carlo results, no individual samples.
# Run at the project root. See data/archive/README.md for the pinned snapshot.
read <- function(name) read.csv(file.path("data/archive",paste0(name,".csv")))
d <- subset(read("design"),m>=2)
m <- subset(read("main_summary"),m>=2)
e <- subset(read("fit_summary"),m>=2)
p <- subset(read("paired_levels"),m>=2)
a <- subset(read("adjusted_power"),m>=2)
r <- subset(read("levels"),m>=2)
stopifnot(nrow(d)==156L,!anyDuplicated(d$id),all(m$complete),all(m$failed==0L),all(p$complete),
          all(m$valid==m$reps),all(m$B==999 & m$L==256 & m$n_grids==20),sum(m$valid)==3897000,
          all(p$valid==p$planned),all(p$B_other[!p$method%in%"halfB"]==999))
keys <- function(id,level) paste(id,level)
lookup <- function(u) match(keys(r$id,r$nominal),keys(u$id,u$nominal))
rates <- r[c("id","family","scenario","m","n","alpha","scale","regime","valid","nominal")]
rates$HS <- r$rate; rates$HS_lo <- r$ci_low; rates$HS_hi <- r$ci_high; rates$HS_check <- r$status
names4 <- c(HS="HS",direct="H",laplace="L",moment="M")
for(method in names(names4)[-1]) {
  u <- p[p$method==method,]; u <- u[lookup(u),]
  stopifnot(all(abs(u$rate_main-r$rate)<1e-12),all(abs(u$rate_main-u$rate_other-u$difference)<1e-12),
            all(round(u$difference*u$valid)==u$main_only-u$other_only),all(u$valid==r$valid))
  key <- names4[[method]]
  rates[[key]] <- u$rate_other
  rates[[paste0(key,"_lo")]] <- u$other_low
  rates[[paste0(key,"_hi")]] <- u$other_high
  rates[[paste0(key,"_check")]] <- u$other_status
}
for(k in names(names4)) {
  v <- a[a$method==k,]
  stopifnot(nrow(v)==76L,all(abs(v$nominal_rate-rates[[names4[[k]]]][match(
    keys(v$id,.05),keys(rates$id,rates$nominal))])<1e-12))
}
write.csv(rates,"results/archive_rates.csv",row.names=FALSE)
null <- subset(rates,family=="null")
meth <- unname(names4)
out <- function(s,file) writeLines(s,paste0("paper/tables/",file,".tex"))
rows <- function(z) paste0(apply(z,1,paste,collapse=" & ")," \\\\")
pct <- function(x,k=1) sprintf(paste0("%.",k,"f"),100*x)
size <- do.call(rbind,lapply(meth,function(k) {
  u <- null[null$nominal==.05,k]
  stat <- null[[paste0(k,"_check")]]
  z <- stat[null$nominal==.05]
  data.frame(method=k,min=min(u),max=max(u),inside=sum(z=="equivalent"),
    low=sum(z=="low"),high=sum(z=="high"),unresolved=sum(z=="inconclusive"),
    inside_01=sum(stat[null$nominal==.01]=="equivalent"),inside_10=sum(stat[null$nominal==.10]=="equivalent"))
}))
write.csv(size,"results/size.csv",row.names=FALSE)
out(rows(with(size,cbind(method,pct(min,2),pct(max,2),inside,low,high,unresolved,inside_01,inside_10))),"size")
idx <- c("mixture","mixture_weak","directional","directional_weak","lognormal","inverse",
         "shape_mix","contamination","trace_fixed","copula_weak","bartlett_skew","tail_f16",
         "local_scale","local_weak","local_corr")
labels <- c("Correlation, 0.68","Correlation, 0.30","Axes, all","Axes, 20\\%",
         "Lognormal","Inverse","Shape mixture","Scale contamination","Fixed trace",
         "Trace--shape coupling","Skew factor","Radial $F$","Local scale, 2",
         "Local scale, 0.5","Local correlation")
power <- function(n0) {
  z <- subset(rates,m==3 & n==n0 & scale=="I" & nominal==.05 & family%in%c("alternative","local"))
  stopifnot(length(idx)==nrow(z),setequal(idx,z$scenario))
  z[match(idx,z$scenario),meth]
}
out(rows(cbind(labels,apply(power(25),2,pct),apply(power(100),2,pct))),"power")
z <- e[match(c(1,2,62,3,4,59),e$id),]
out(rows(with(z,cbind(sprintf("%.2f",alpha),n,sprintf("%.2f",alpha_bias_pct),
             sprintf("%.2f",alpha_rmse_pct),sprintf("%.2f",sigma_rmse_pct),
             sprintf("%.2f",omega_rmse_pct),sprintf("%.2f",clipped_pct)))),"fit")
x <- subset(p,nominal==.05 & method%in%names(names4))
x$either <- x$rate_main+x$other_only/x$valid
write.csv(x,"results/archive_pairs.csv",row.names=FALSE)
# Four point-interval panels share a common vertical scale.
dir.create("paper/figures",recursive=TRUE,showWarnings=FALSE)
fig <- "paper/figures/calibration.pdf"
if(capabilities("cairo")) {
  cairo_pdf(fig,width=6.9,height=4.6,pointsize=11,family="sans")
} else {
  pdf(fig,width=6.9,height=4.6,pointsize=11,useDingbats=FALSE)
}
cols <- c("#942B47","#005A78","#A25906","#253239")
par(mfrow=c(2,2),mar=c(2.05,2.4,1.3,.45),oma=c(1.6,1.8,1.6,0),
    mgp=c(1.6,.35,0),tcl=-.2,las=1,bty="l",fg="#333333",family="sans")
for(m0 in 2:3) for(shape in c(m0-.45,m0+2)) {
  u <- subset(null,nominal==.05 & scale=="I" & m==m0 & abs(alpha-shape)<1e-10)
  u <- u[order(u$n),]; stopifnot(nrow(u)==5)
  plot(0,type="n",xlim=c(.55,5.45),ylim=c(3,7.35),axes=FALSE,xlab="",ylab="")
  rect(.5,4,5.5,6,col="#EAF0F1",border=NA)
  abline(h=5,col="#637479",lty=2)
  axis(1,1:5,labels=u$n); axis(2,3:7)
  mtext(bquote(italic(m)==.(m0)*","~~alpha==.(shape)),side=3,adj=.08,line=.04,cex=.85)
  for(j in 1:4) {
    pos <- 1:5+(j-2.5)*.155
    segments(pos,100*u[[paste0(meth[j],"_lo")]],pos,100*u[[paste0(meth[j],"_hi")]],col=cols[j],lwd=1.2)
    points(pos,100*u[[meth[j]]],pch=c(16,17,15,4)[j],col=cols[j],cex=.8,lwd=1.3)
  }
}
mtext("Sample size",side=1,outer=TRUE,line=.2,cex=.9)
mtext("Rejection rate (%)",side=2,outer=TRUE,line=.2,las=0,cex=.9)
par(fig=c(0,1,0,1),mar=rep(0,4),oma=rep(0,4),new=TRUE)
plot.new(); legend("top",legend=c("HS","H","L","M"),ncol=4,bty="n",col=cols,pch=c(16,17,15,4),cex=1)
invisible(dev.off())
# Summary statistics for cross-checks against the prose.
sink("results/archive_checks.txt")
print(aggregate(reps~family,d,sum));print(size)
print(subset(x,id%in%c(2,82,83,89,90,164),select=c(id,method,rate_main,rate_other,difference,ci_low,ci_high,either)))
print(subset(m,id%in%c(1,2,16,3,4),select=c(id,rate,ci_low,ci_high,mean_p,grid_D,worst_cutoff,worst_gap)))
print(aggregate(abs(adjusted_minus_nominal)~method,a,function(x) c(median=median(x),max=max(x))))
print(subset(a,id%in%c(82,83,89,90),select=c(id,method,adjusted_power,ci_low,ci_high)))
print(aggregate(rate~method,transform(subset(p,method%in%c("halfB","halfL") & nominal==.05),rate=flip_rate),median))
s <- subset(read("sensitivity_summary"),m>=2 & change%in%c("B1999","L512","other_grid","fitted_scale"))
if(nrow(s)) print(aggregate(flip_rate_05~change,s,median))
sink()
