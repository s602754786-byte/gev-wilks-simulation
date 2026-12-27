RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(781903L)
x <- match(d$n,sizes)+runif(nrow(d),-.155,.155)
axis_transform <- function(r) asinh(r/.1)
y <- axis_transform(d$remainder)
tick_values <- c(-30,-10,-2,-.5,-.1,0,.1,.5,2,10,30)
ticks <- axis_transform(tick_values)
lim <- max(abs(c(y,ticks)))+.20
stopifnot(max(abs(.1*sinh(y)-d$remainder))<1e-10)
ink <- "#182F42"
muted <- "#425F73"
blue <- adjustcolor("#156787",alpha.f=.40)
red <- "#C34D32"

draw <- function(width,height) {
  w <- width
  h <- height
  par(mar=rep(0,4),xaxs="i",yaxs="i",fg=ink,col.axis=muted)
  plot.new()
  plot.window(c(0,w),c(0,h))
  text(.28,9.68,"LAN Remainder at the MLE for Different GEV Shape Parameters",
       adj=0,cex=1.49,font=2,col=ink)
  text(.28,9.34,paste0(format(reps,big.mark=",",trim=TRUE),
       " replicates per group     |     Shared asinh scale: asinh(R / 0.1)     |     Tick labels show the original remainder"),
       adj=0,cex=.98,col=muted)
  segments(.28,9.09,w-.28,9.09,col="#D7E2E8",lwd=1.3)
  text(.17,4.76,"LAN remainder",srt=90,cex=1.11,col=ink)
  text(w/2+.16,.21,"Sample size n",cex=1.11,col=ink)
  left <- .95+c(0:3, .5+0:2)*4.34
  bottom <- .78+(1-0:6 %/% 4)*4.27
  for (j in seq_along(shapes)) {
    title <- bquote(gamma[0] == .(sprintf("%.2f",shapes[j])))
    text(left[j]+1.845,bottom[j]+3.78,title,col=ink,cex=1.18)
  }
  for (j in seq_along(shapes)) {
    idx <- which(d$gamma0==shapes[j])
    stopifnot(length(idx)==3L*reps,all(abs(y[idx])<lim))
    par(fig=c(left[j]/w,(left[j]+3.69)/w,bottom[j]/h,(bottom[j]+3.50)/h),
        mar=rep(0,4),new=TRUE,las=1,mgp=c(1.7,.42,0),tcl=-.16)
    plot.new()
    plot.window(c(.53,3.47),c(-lim,lim))
    abline(h=ticks,col="#E5EDF2",lwd=.78)
    points(x[idx],y[idx],pch=16,cex=.32,col=blue)
    abline(h=0,lty="dashed",lwd=1.25,col=red)
    axis(1,at=1:3,labels=as.character(sizes),cex.axis=.91,col="#ABC1CD",col.ticks=muted)
    axis(2,at=ticks,labels=as.character(tick_values),cex.axis=.81,col="#ABC1CD",col.ticks=muted)
    box(col="#B9CAD3",lwd=.7)
  }
}

render(file.path(figures,"LAN_Remainder_all_shapes"),17.94,10,draw,dpi=320)
