numericalDerivatives <- function(b, objective, ...) {
    values <- marqLevAlg::deriva(b = b, funcpa = objective, ...)$v
    split <- length(values) - length(b)
    list(info = values[seq_len(split)], score = values[split + seq_along(b)])
}

gaussianDerivatives <- function(visits, ng, design, membership, prior, weights, beta,
                                positions, blocks, theta, ne = 0L, event = NULL) {
    ns <- length(visits)
    nx <- nrow(beta)
    nz <- ncol(design) - nx - 1L
    m <- length(theta)
    if (any(!is.finite(event)) || any(!is.finite(theta))) return(NULL)
    ans <- .Fortran(C_hlmederiv, as.integer(ns), as.integer(ng), as.integer(nrow(design)),
                    as.integer(nx), as.integer(nz), as.integer(length(membership) / ns),
                    as.integer(nrow(positions)), as.integer(blocks), as.integer(m),
                    as.integer(visits), as.double(design), as.double(membership),
                    as.integer(prior), as.double(weights), as.integer(beta),
                    as.integer(positions[, 1]), as.integer(positions[, 2]), as.double(theta),
                    score = double(m), info = double(m * m), status = integer(1),
                    as.integer(ne), event = as.double(event))
    if (ans$status != 0 || any(!is.finite(c(ans$score, ans$info)))) return(NULL)
    list(score = ans$score, info = matrix(ans$info, m),
         post = if (ne) matrix(ans$event[seq_len(ns * ng)], ns, ng))
}

hlmeDerivatives <- function(y, x, visits, ng, idg, idea, idprob, idiag, nwg,
                            prior, weights, fixed, fixedValues, linearLink = FALSE, eventModel = NULL) {
    ns <- length(visits)
    x <- matrix(x, nrow = length(y))
    nx <- sum(idg != 0)
    nz <- sum(idea)
    nw <- if (ng > 1) sum(idprob) else 0L
    design <- cbind(y, x[, idg != 0, drop = FALSE], x[, idea == 1, drop = FALSE])
    membership <- if (nw) x[cumsum(visits) - visits + 1L, idprob == 1, drop = FALSE] else numeric()
    width <- ifelse(idg[idg != 0] == 2, ng, 1L)
    ne <- if (is.null(eventModel)) 0L else eventModel$count
    prefix <- nw * (ng - 1L) + ne
    first <- prefix + cumsum(width) - width + 1L
    beta <- first + outer(width > 1L, seq_len(ng) - 1L)
    positions <- if (idiag) cbind(seq_len(nz), seq_len(nz)) else
        which(upper.tri(matrix(0, nz, nz), diag = TRUE), arr.ind = TRUE)[, 2:1, drop = FALSE]
    nl <- nrow(positions)
    blocks <- if (nwg) ng else 1L
    last <- length(fixed)
    chol <- prefix + sum(width) + seq_len(nl)
    sourceChol <- chol - as.integer(linearLink)
    if (sourceChol[nl] + blocks + as.integer(linearLink) != last ||
        length(weights) != ns * ng || sum(visits) != length(y)) return(NULL)
    slopes <- prefix + seq_len(sum(width) - 1L)
    intercepts <- prefix + seq_len(width[1])
    free <- fixed == 0
    template <- numeric(last)
    if (any(!free)) template[!free] <- fixedValues
    m <- last + (blocks - 1L) * (nl - 1L)
    previous <- NULL
    result <- NULL

    evaluate <- function(b, ...) {
        if (identical(previous, b)) return(result)
        full <- template
        full[free] <- b
        sigma <- full[last]
        scales <- c(full[sourceChol[nl] + seq_len(blocks - 1L)], 1)
        if (linearLink) {
            # The latent intercept is zero in class one. The link adds its location to every class.
            means <- c(full[seq_len(prefix)], 0, sigma * full[slopes])
            means[intercepts] <- means[intercepts] + full[last - 1L]
            theta <- c(means, outer(full[sourceChol], scales), sigma)
        } else {
            theta <- c(full[seq_len(chol[1] - 1L)], outer(full[chol], scales / sigma), sigma)
        }
        valid <- length(theta) == m && all(is.finite(theta)) && sigma != 0 && (!linearLink || sigma > 0)
        if (valid) {
            event <- if (ne) eventModel$terms(full) else NULL
            ans <- gaussianDerivatives(visits, ng, design, membership, prior, weights, beta,
                                       positions, blocks, theta, ne, event$data)
            valid <- !is.null(ans)
        }
        if (!valid) {
            objective <- if (ne) loglikJointlcmm else if (linearLink) logliklcmm else loglikhlme
            value <- numericalDerivatives(b, objective, ...)
        } else {
            # Information under a nonlinear change of parameters also needs the score-weighted second derivatives.
            jac <- matrix(0, m, last)
            diag(jac) <- as.numeric(seq_len(last) <= if (linearLink) prefix else chol[1] - 1L)
            jac[m, last] <- 1
            correction <- matrix(0, last, last)
            if (linearLink) {
                jac[intercepts, last - 1L] <- 1
                jac[cbind(slopes + 1L, slopes)] <- sigma
                jac[slopes + 1L, last] <- full[slopes]
                correction[slopes, last] <- -ans$score[slopes + 1L]
            }
            divisor <- if (linearLink) 1 else sigma
            for (g in seq_len(blocks)) {
                rows <- chol + (g - 1L) * nl
                grad <- ans$score[rows]
                jac[cbind(rows, sourceChol)] <- scales[g] / divisor
                if (!linearLink) {
                    jac[rows, last] <- -theta[rows] / sigma
                    correction[chol, last] <- correction[chol, last] + grad * scales[g] / sigma^2
                    correction[last, last] <- correction[last, last] - sum(grad * theta[rows]) / sigma^2
                }
                if (g < blocks) {
                    scale <- sourceChol[nl] + g
                    jac[rows, scale] <- full[sourceChol] / divisor
                    correction[sourceChol, scale] <- -grad / divisor
                    if (!linearLink) correction[scale, last] <- sum(grad * full[chol]) / sigma^2
                }
            }
            info <- crossprod(jac, ans$info %*% jac) + correction + t(correction)
            if (ne) {
                indices <- eventModel$indices
                info[indices, indices] <- info[indices, indices] + event$information(ans$post)
            }
            value <- list(score = drop(crossprod(jac, ans$score))[free], info = info[free, free, drop = FALSE])
        }
        previous <<- b
        result <<- value
        value
    }
    list(gr = function(b, ...) evaluate(b, ...)$score,
         hess = function(b, ...) evaluate(b, ...)$info)
}

fitGaussianModel <- function(b, objective, derivatives, clustertype, convB, convL, convG,
                             indexHr, verbose, nproc, maxiter, ..., refine = TRUE, betaInformation = FALSE) {
    res <- mla(b=b, m=length(b), fn=objective, gr=derivatives$gr, hess=derivatives$hess,
               clustertype=clustertype, .packages=NULL, epsa=convB, epsb=convL, epsd=convG,
               partialH=indexHr, digits=8, print.info=verbose, blinding=FALSE, multipleTry=25,
               file="", nproc=if (is.null(derivatives)) nproc else 1, maxiter=maxiter,
               minimize=FALSE, ...)
    if (refine && !is.null(derivatives) && res$istop == 1 && res$ni < maxiter &&
        is.finite(res$rdm) && res$rdm > 0) {
        res <- refineGaussianFit(res, derivatives, convB, convL, objective, ...)
    }
    if (betaInformation && res$istop == 1) {
        res$v <- betaCovariance(res, objective, ...)
    }
    res
}

betaCovariance <- function(fit, objective, ...) {
    # Short finite differences lose precision when the cohort log likelihood is large.
    likelihood <- function(b) {
        value <- objective(b, ...)
        if (!is.finite(value) || value == -1e9) return(NA_real_)
        value
    }
    tryCatch({
        info <- -numDeriv::hessian(likelihood, fit$b, method.args=list(d=.005, eps=.0001, r=2))
        covariance <- chol2inv(chol(info))
        if (!all(is.finite(covariance))) return(fit$v)
        covariance[upper.tri(covariance, diag=TRUE)]
    }, error=function(e) fit$v)
}

refineGaussianFit <- function(fit, derivatives, convB, convL, objective, ...) {
    # A damped step can meet the stopping tolerances while leaving a measurable score.
    m <- length(fit$b)
    covariance <- matrix(0, m, m)
    upper <- upper.tri(covariance, diag = TRUE)
    covariance[upper] <- fit$v
    covariance[lower.tri(covariance)] <- t(covariance)[lower.tri(covariance)]
    step <- drop(covariance %*% fit$grad)
    change <- sum(step^2)
    if (!is.finite(change) || change >= convB) return(fit)
    candidate <- fit$b + step
    value <- objective(candidate, ...)
    gain <- value - fit$fn.value
    if (!is.finite(gain) || gain < 0 || gain >= convL || value == -1e9) return(fit)

    info <- derivatives$hess(candidate, ...)
    if (!is.matrix(info)) return(fit)
    factor <- tryCatch(chol(info), error = function(e) NULL)
    if (is.null(factor) || !all(is.finite(factor))) return(fit)
    covariance <- chol2inv(factor)
    score <- derivatives$gr(candidate, ...)
    distance <- sum(score * (covariance %*% score)) / m
    if (!is.finite(distance) || distance >= fit$rdm) return(fit)
    fit$b <- candidate
    fit$fn.value <- value
    fit$v <- covariance[upper]
    fit$grad <- score
    fit$ca <- change
    fit$cb <- gain
    fit$rdm <- distance
    fit$ni <- fit$ni + 1L
    fit
}
