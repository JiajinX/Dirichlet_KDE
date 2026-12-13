# 1. Create proposal density q as a smoothed version of the true density
# 2. Generate large samples of q
IE_samp <- function(mix, n = 1e4, fct = 1.2) {
  isdir <- class(mix) == "dirmix"
  q <- mix
  if (isdir) {
    mode <- attr(mix, "mode")
    h <- fct / (rowSums(mix$alpha) - ncol(mix$alpha)) # Larger bandwidth
    q$alpha <- mode / h + 1
  } else { # normix
    m <- length(mix$pr)
    if (is.vector(mix$mu)) {
      q$Sigma <- mix$Sigma * fct
    } else {
      D <- ncol(mix$Sigma)
      spSig <- split(mix$Sigma, rep(1:m, each = D)) # Split sigma
      heavySig <- lapply(spSig, function(x) {
        dim(x) <- c(D, D)
        diag(x) <- diag(x) * fct
        x
      })
      q$Sigma <- do.call(rbind, heavySig)
    }
  }
  sp <- rmix(n, q)
  if (!isdir) sp <- ilrts(sp)
  dmix <- dspx(sp, mix)
  idx <- dmix > 1e-10
  sp <- if (isdir) sp[idx, ] else select_ilrx(sp, idx)
  # Delete points with too tiny density
  dq <- dspx(sp, q)
  dmix <- dmix[idx]
  list(x = sp, dmix = dmix, dhv = dq)
  # Density of mix and heavier tail mixture
}

IE <- function(samp, est) {
  x <- samp$x
  if (inherits(samp$x, "ilrx")) x <- x$sx
  ed <- ddirpred(x, est)
  td <- samp$dmix
  hvd <- samp$dhv
  iae <- mean(abs(td - ed) / hvd)
  ise <- mean((td - ed)^2 / hvd)
  list(iae = iae, ise = ise)
}

# Sample from uniform distribution
DIE_samp <- function(mix, n = 1e4) {
  D <- if (inherits(mix, "dirmix")) NCOL(mix$alpha) else NCOL(mix$mu) + 1
  sp <- gtools::rdirichlet(n, rep(1, D))
  pdmix <- pdspx(sp, mix)
  idx <- rowSums(abs(pdmix) < 1e-10) == 0
  sp <- sp[idx, ]
  pdmix <- pdmix[idx, ]
  list(x = sp, pdmix = pdmix, vol = exp(-lfactorial(D - 1)))
}

DIE <- function(samp, est) {
  epd <- pddir(samp$x, est)
  tpd <- samp$pdmix
  vol <- samp$vol
  iae <- mean(rowSums(abs(tpd - epd))) * vol
  ise <- mean(rowSums((tpd - epd)^2)) * vol
  list(iae = iae, ise = ise)
}

IEbeta <- function(mix0, est, r) {
  if (r == 0) {
    dens <- function(x1, obj) dspx(cbind(x1, 1 - x1), obj)
  } else {
    dens <- function(x1, obj) {
      pd <- pdspx(cbind(x1, 1 - x1), obj, proj = FALSE)
      pd[, 1] - pd[, 2]
    }
  }
  diffd <- function(x1) dens(x1, mix0) - dens(x1, est)
  intg <- function(f) integrate(f, 0, 1, rel.tol = 1e-6, subdivisions = 1e3)$value
  iae <- intg(function(x1) abs(diffd(x1)))
  ise <- intg(function(x1) diffd(x1)^2)
  if (r == 1) ise <- ise / 2
  list(iae = iae, ise = ise)
}
