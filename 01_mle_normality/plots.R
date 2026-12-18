qq_page <- function(groups, directions=NULL) {
  projected <- !is.null(directions)
  k <- if (projected) nrow(directions) else 4L
  side <- if (projected) 2.03 else 2.55
  gap <- .41
  x0 <- 1.24
  y0 <- .75
  width <- x0 + k*(side+gap)-gap + .27
  height <- y0 + 3*(side+gap)-gap + if (projected) 1.53 else 1.30
  normal <- unlist(lapply(groups, function(group)
    if (projected) group else group[1:3]), use.names=FALSE)
  max_size <- max(vapply(groups, function(group) length(group[[1]]), 0L))
  bound <- max(abs(normal), qnorm(max(ppoints(max_size))))
  limit <- ceiling((bound+.15)*2)/2
  if (!projected) {
    max_d <- max(vapply(groups, function(x) max(x[[4]],qchisq(ppoints(length(x[[4]])),3)),0.0))
    upper_d <- 2*ceiling((max_d+.5)/2)
  }
  draw <- function(w,h) {
    title <- if (projected) "Random projection Q-Q plots" else "Marginal and Mahalanobis Q-Q plots"
    subtitle <- if (projected)
      "True GEV parameters (0, 0, 1)     |     Unit vectors in (shape, location, scale) order     |     Reference line  y = x" else
      "True GEV parameters (0, 0, 1)     |     Standard normal margins and chi-square distance (3 df)     |     Reference line  y = x"
    canvas(w,h,title,subtitle)
    for (j in seq_len(k)) {
      mid <- x0+(j-1)*(side+gap)+side/2
      label <- if (projected) paste("Direction",j) else
        c("Shape","Location","Scale","Squared Mahalanobis distance")[j]
      text(mid,h-.98,label,font=2,cex=if (j==4 && !projected) .92 else 1.02,col=ink)
      if (projected)
        text(mid,h-1.22,sprintf("(% .2f, % .2f, % .2f)",directions[j,1],
                                 directions[j,2],directions[j,3]),cex=.82,col=muted)
    }
    for (i in seq_along(groups))
      text(.65,y0+(3-i)*(side+gap)+side/2,paste0("n = ",sizes[i]),
           srt=90,font=2,cex=.99,col=ink)
    text(.19,h/2,"Empirical quantiles",srt=90,col=muted,cex=1.02)
    text(w/2,.22,if (projected) "Theoretical standard normal quantiles" else
           "Theoretical quantiles",col=muted,cex=1.02)
    for (i in seq_along(groups)) for (j in seq_len(k)) {
      chi <- !projected && j==4
      obs <- sort(groups[[i]][[j]])
      prob <- ppoints(length(obs))
      q <- if (chi) qchisq(prob,3) else qnorm(prob)
      lim <- if (chi) c(0,upper_d) else c(-limit,limit)
      stopifnot(all(range(obs,q)>=lim[1]), all(range(obs,q)<=lim[2]))
      ticks <- pretty(lim,n=5)
      ticks <- ticks[ticks>=lim[1] & ticks<=lim[2]]
      plot_area(w,h,x0+(j-1)*(side+gap), y0+(3-i)*(side+gap),side,side,lim,lim)
      abline(h=ticks,v=ticks,col=grid_col,lwd=.7)
      abline(a=0,b=1,col=red,lwd=1.25)
      points(q,obs,pch=16,cex=if (projected) .30 else .34,col=blue)
      axis(1,at=ticks,cex.axis=.79,col=rule,col.ticks=muted)
      axis(2,at=ticks,cex.axis=.79,col=rule,col.ticks=muted)
      box(col="#B9CAD3",lwd=.8)
    }
  }
  list(width=width,height=height,draw=draw)
}
