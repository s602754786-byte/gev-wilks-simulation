sample_label <- function(n) format(n, big.mark=",", scientific=FALSE, trim=TRUE)

qq_data <- function(lr) {
  stopifnot(length(lr)>0,all(is.finite(lr)),all(lr>=0))
  p <- ppoints(length(lr))
  q <- qchisq(p,df=3)
  stopifnot(max(abs(pchisq(q,df=3)-p))<1e-12)
  list(theoretical=q, empirical=sort(lr))
}

draw_qq <- function(groups, n, shapes, upper) {
  function(w,h) {
    title <- sprintf("Chi-square Q-Q plots of LRT statistics   (n = %s)",sample_label(n))
    sizes <- vapply(groups,function(g) length(g$empirical),0L)
    info <- if (length(unique(sizes))==1) {
      paste(sample_label(sizes[1]),"valid samples per shape")
    } else "Valid samples only"
    canvas(w,h,title,paste("GEV model     |     Chi-square reference with 3 df     |    ",
                            info,"    |     Reference line  y = x"))
    side <- 3.06
    left <- .86
    bottom <- .74
    gap_x <- .49
    gap_y <- .79
    text(.18,h/2-.17,"Empirical quantiles",srt=90,cex=1.05,col=muted)
    text((w+.48)/2,.18,"Theoretical quantiles",cex=1.05,col=muted)
    panel_id <- seq_along(groups)-1L
    xs <- left+(panel_id %% 4)*(side+gap_x)
    ys <- bottom+(1-panel_id %/% 4)*(side+gap_y)
    for (j in seq_along(groups)) {
      label <- bquote(gamma[0] == .(sprintf("%.2f",shapes[j])))
      if (shapes[j] <= -0.5) label <- bquote(.(label) ~ "(nonregular)")
      text(xs[j]+side/2,ys[j]+side+.23,label,col=ink,cex=1.15)
    }
    lim <- c(0,upper)
    ticks <- pretty(lim,n=6)
    ticks <- ticks[ticks>=0 & ticks<=upper]
    for (j in seq_along(groups)) {
      panel <- groups[[j]]
      stopifnot(max(panel$theoretical,panel$empirical)<upper)
      plot_area(w,h,xs[j],ys[j],side,side,lim,lim)
      abline(h=ticks,v=ticks,col=grid_col,lwd=.7)
      abline(a=0,b=1,col=red,lwd=1.25)
      points(panel$theoretical,panel$empirical,pch=16,cex=.36,col=blue)
      axis(1,at=ticks,cex.axis=.84,col=rule,col.ticks=muted)
      axis(2,at=ticks,cex.axis=.84,col=rule,col.ticks=muted)
      box(col="#B9CAD3",lwd=.8)
    }
  }
}
