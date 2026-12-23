source("R/warp.R")
d <- subset(read.csv("results/warp.csv"),level==.05)
tab <- function(key) sapply(methods4,function(k) {
  x <- subset(d,method==k); x[order(x$id),key]
})
n <- tab("nested"); w <- tab("warp"); b <- tab("mean_B")
label <- c("Null, 2, 25, 1.55","Null, 2, 25, 4","Null, 2, 25, 50","Null, 2, 42, 2.91",
           "Null, 3, 10, 2.55","Null, 3, 10, 5","Matrix beta","Uniform scatter",
           "Noncentral","Radial tail","Matched moments","Tilted axes","Trace coupling")
s <- cbind(label,apply(100*n,2,sprintf,fmt="%.1f"),apply(100*(w-n),2,sprintf,fmt="%+.1f"),
           sprintf("%.0f",b[,1]))
writeLines(paste0(apply(s,1,paste,collapse=" & ")," \\\\"),"paper/tables/warp.tex")
print(round(100*n,3)); print(round(100*w,3)); print(1-mean(b)/199)
print(1-sum(b[1:6,1])/(6*199));print(colMeans(tab("flips")))
print(subset(d,id==10))
