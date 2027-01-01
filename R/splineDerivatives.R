splineDerivatives <- function(y, x, visits, idg, idea, idiag, knots, fixed, fixedValues) {
    levels <- unique(y)
    n <- length(levels)
    width <- length(knots) + 2L
    if (any(diff(knots) <= 0) || any(!is.finite(y))) return(NULL)
    padded <- c(knots[1], knots[1], knots, rep(knots[length(knots)], 2))
    basis <- .Fortran(C_lcmmsplinebasis, n, width, as.double(levels), as.double(padded),
                      m2=double(n), m1=double(n), m0=double(n),
                      i2=double(n), i1=double(n), i0=double(n),
                      span=integer(n), status=integer(1))
    if (basis$status != 0) return(NULL)

    # Only three basis functions vary inside each knot interval.
    integrated <- outer(basis$span, seq_len(width - 1L), ">") * 1
    density <- matrix(0, n, width - 1L)
    active <- cbind(rep(seq_len(n), 3), as.vector(outer(basis$span, 0:2, "+")))
    integrated[active] <- c(basis$i2, basis$i1, basis$i0)
    density[active] <- c(basis$m2, basis$m1, basis$m0)
    rows <- match(y, levels)
    counts <- tabulate(rows, nbins=n)

    # Move the transformed response to the design side with a minus sign.
    x <- matrix(x, nrow=length(y))
    design <- cbind(0, x[, idg == 1 & seq_along(idg) != 1, drop=FALSE],
                    -1, -integrated[rows, , drop=FALSE], x[, idea == 1, drop=FALSE])
    nz <- sum(idea)
    positions <- if (idiag) cbind(seq_len(nz), seq_len(nz)) else
        which(upper.tri(matrix(0, nz, nz), diag=TRUE), arr.ind=TRUE)[, 2:1, drop=FALSE]
    m <- length(fixed)
    slopes <- sum(idg == 1) - 1L
    if (slopes + nrow(positions) + width != m) return(NULL)
    link <- m - width + seq_len(width)
    squared <- link[-1]
    kernelOrder <- c(seq_len(slopes), link, slopes + seq_len(nrow(positions)))
    inverse <- order(kernelOrder)
    beta <- matrix(seq_len(slopes + width))
    free <- fixed == 0
    full <- numeric(m)
    if (any(!free)) full[!free] <- fixedValues
    previous <- result <- NULL

    evaluate <- function(b, ...) {
        if (identical(previous, b)) return(result)
        full[free] <- b
        theta <- full
        theta[squared] <- full[squared]^2
        jacobian <- drop(density %*% theta[squared])
        ans <- if (all(is.finite(jacobian) & jacobian > 0)) {
            gaussianDerivatives(visits, 1L, design, numeric(), integer(length(visits)),
                                rep(1, length(visits)), beta, positions, 1L, c(theta[kernelOrder], 1))
        }
        if (is.null(ans)) {
            value <- numericalDerivatives(b, logliklcmm, ...)
        } else {
            score <- ans$score[inverse]
            info <- ans$info[inverse, inverse, drop=FALSE]
            ratio <- density / jacobian
            score[squared] <- score[squared] + drop(crossprod(ratio, counts))
            info[squared, squared] <- info[squared, squared] + crossprod(ratio, counts * ratio)
            # The second derivative of each squared coefficient contributes to observed information.
            scale <- rep(1, m)
            scale[squared] <- 2 * full[squared]
            info <- info * outer(scale, scale)
            diagonal <- cbind(squared, squared)
            info[diagonal] <- info[diagonal] - 2 * score[squared]
            value <- list(score=(score * scale)[free], info=info[free, free, drop=FALSE])
        }
        previous <<- b
        result <<- value
        value
    }
    list(gr=function(b, ...) evaluate(b, ...)$score,
         hess=function(b, ...) evaluate(b, ...)$info)
}
