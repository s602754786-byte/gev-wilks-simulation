# Base graphics. Physical panel dimensions are in inches in both devices.
ink <- "#182F42"
muted <- "#425F73"
blue <- "#156787"
red <- "#C34D32"
rule <- "#D7E2E8"
grid_col <- "#EAF0F3"

render <- function(stem, width, height, draw, dpi=320) {
  for (format in c("pdf","png")) {
    path <- paste0(stem,".",format)
    if (format=="pdf") {
      pdf(path, width=width, height=height, family="Helvetica", pointsize=11,
          useDingbats=FALSE, paper="special", compress=TRUE)
    } else {
      png(path, width=width, height=height, units="in", res=dpi,
          type=if (capabilities("cairo")) "cairo" else getOption("bitmapType"),
          pointsize=11, bg="white")
    }
    tryCatch(draw(width,height), finally=dev.off())
  }
}

canvas <- function(w,h,title,subtitle) {
  par(mar=rep(0,4), xaxs="i", yaxs="i", fg=ink, col.axis=muted)
  plot.new()
  plot.window(c(0,w), c(0,h))
  text(.2,h-.24,title,adj=0,cex=1.48,font=2,col=ink)
  text(.2,h-.54,subtitle,adj=0,cex=.91,col=muted)
  segments(.2,h-.76,w-.2,h-.76,col=rule,lwd=1.3)
}

plot_area <- function(w,h,x,y,dx,dy,xlim,ylim) {
  par(fig=c(x/w,(x+dx)/w,y/h,(y+dy)/h),new=TRUE,mar=rep(0,4),
      mgp=c(1.7,.32,0),tcl=-.17,xaxs="i",yaxs="i",las=1)
  plot.new()
  plot.window(xlim,ylim)
}
