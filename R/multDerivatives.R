posteriorDraws <- function(count, dimensions, antithetic) {
    # Posterior prediction must not advance the stream used for subsequent fits.
    seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
        if (is.null(seed)) {
            if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
                rm(".Random.seed", envir = .GlobalEnv)
        } else {
            assign(".Random.seed", seed, envir = .GlobalEnv)
        }
    })
    # Inversion avoids changing the cached normal variate of Box-Muller.
    draws <- matrix(stats::qnorm(stats::runif(count * dimensions)), count)
    if (antithetic && count > 1L) {
        even <- seq(2L, count, by = 2L)
        draws[even, ] <- -draws[even - 1L, , drop = FALSE]
    }
    draws
}

multDerivatives <- function(y, x, counts, ng, idg, idea, idprob, contrast, idiag, nwg,
                            randomY, prior, weights, fixed, fixedValues) {
    ny <- ncol(counts)
    visits <- rowSums(counts)
    ns <- length(visits)
    marker <- rep(rep(seq_len(ny), ns), as.vector(t(counts)))
    if (length(marker) != length(y) || length(weights) != ns * ng) return(NULL)
    x <- matrix(x, nrow = length(y))
    membership <- if (ng > 1) x[cumsum(visits) - visits + 1L, idprob == 1, drop = FALSE] else numeric()
    logits <- sum(idprob) * (ng - 1L)
    free <- fixed == 0
    last <- length(fixed)
    one <- last + 1L
    zero <- last + 2L
    full <- c(numeric(last), 1, 0)
    if (any(!free)) full[which(!free)] <- fixedValues

    # The latent intercept of the first class and the first random-effect variance are fixed.
    width <- ifelse(idg == 2, ng, idg)
    first <- logits + cumsum(width) - width
    means <- first + outer(idg == 2, seq_len(ng) - 1L)
    means[1, 1] <- zero
    if (idg[1] == 1) means[1, ] <- zero
    active <- which(idg != 0)
    effectEnd <- logits + sum(width) - 1L
    contrastCols <- which(contrast == 1)
    contrastEnd <- effectEnd + length(contrastCols) * (ny - 1L)
    nz <- sum(idea)
    pos <- if (idiag) cbind(seq_len(nz), seq_len(nz)) else
        which(upper.tri(matrix(0, nz, nz), diag = TRUE), arr.ind = TRUE)[, 2:1, drop = FALSE]
    lower <- c(one, contrastEnd + seq_len(nrow(pos) - 1L))
    blocks <- if (nwg) ng else 1L
    scaleStart <- contrastEnd + nrow(pos) - 1L
    scales <- c(scaleStart + seq_len(blocks - 1L), one)
    noise <- scaleStart + blocks - 1L + seq_len(ny)
    location <- noise[ny] + ny * randomY + 2L * seq_len(ny) - 1L
    link <- location + 1L
    if (link[ny] != last) return(NULL)

    # Divide each observation by its marker noise. Each resulting coefficient is a*b/(c*d).
    meanDesign <- randomDesign <- positions <- vector("list", ny)
    meanMap <- vector("list", ng * ny)
    lowerMap <- vector("list", blocks * ny)
    zz <- x[, idea == 1, drop = FALSE]
    if (randomY) zz <- cbind(zz, 1)
    for (k in seq_len(ny)) {
        mask <- as.numeric(marker == k)
        xx <- x[, active, drop = FALSE]
        map <- means[active, , drop = FALSE]
        for (j in seq_along(contrastCols)) {
            contrastIndex <- seq_len(ny - 1L)
            xx <- cbind(xx, outer(x[, contrastCols[j]], (k == contrastIndex) - (k == ny)))
            map <- rbind(map, matrix(effectEnd + (j - 1L) * (ny - 1L) + contrastIndex, ny - 1L, ng))
        }
        meanDesign[[k]] <- mask * cbind(xx, 1, -y)
        # The Fortran kernel groups coefficients by class, then by marker.
        for (g in seq_len(ng)) {
            meanMap[[(g - 1L) * ny + k]] <- rbind(
                cbind(map[, g], one, noise[k], one),
                c(location[k], one, noise[k], link[k]),
                c(one, one, noise[k], link[k]))
        }
        randomDesign[[k]] <- mask * zz
        positions[[k]] <- cbind(pos[, 1] + (k - 1L) * ncol(zz), pos[, 2])
        if (randomY) positions[[k]] <- rbind(positions[[k]], c(k * ncol(zz), nz + k))
        for (g in seq_len(blocks)) {
            entries <- cbind(lower, scales[g], noise[k], one)
            if (randomY) entries <- rbind(entries, c(noise[k] + ny, one, noise[k], one))
            lowerMap[[(g - 1L) * ny + k]] <- entries
        }
    }
    design <- cbind(0, do.call(cbind, meanDesign), do.call(cbind, randomDesign))
    positions <- do.call(rbind, positions)
    meanMap <- do.call(rbind, meanMap)
    beta <- matrix(logits + seq_len(nrow(meanMap)), ncol = ng)
    mapping <- rbind(if (logits) cbind(seq_len(logits), one, one, one),
                     meanMap, do.call(rbind, lowerMap), rep(one, 4))
    m <- nrow(mapping)
    normalization <- c(noise, link)
    observations <- rep(colSums(counts), 2L)
    freeIndices <- which(free)
    previous <- result <- NULL

    evaluate <- function(b, ...) {
        if (identical(b, previous)) return(result)
        full[freeIndices] <- b
        z <- matrix(full[mapping], m, 4)
        inverse <- 1 / (z[, 3] * z[, 4])
        theta <- z[, 1] * z[, 2] * inverse
        ans <- if (all(full[link] > 0)) gaussianDerivatives(visits, ng, design, membership,
                             prior, weights, beta, positions, blocks, theta)
        if (is.null(ans)) {
            value <- numericalDerivatives(b, loglikmultlcmm, ...)
        } else {
            jac <- matrix(0, m, last + 2L)
            slope <- cbind(z[, 2] * inverse, z[, 1] * inverse, -theta / z[, 3], -theta / z[, 4])
            for (j in 1:4) jac[cbind(seq_len(m), mapping[, j])] <- slope[, j]
            jac <- jac[, seq_len(last), drop = FALSE]
            score <- drop(crossprod(jac, ans$score))
            info <- crossprod(jac, ans$info %*% jac)
            # Several transformed coefficients can share one physical scale parameter.
            for (j in 1:4) for (k in j:4) {
                use <- which(mapping[, j] <= last & mapping[, k] <= last)
                if (!length(use) || (j == k && j <= 2)) next
                second <- if (k == 2) inverse else -slope[, j] / z[, k] * (1 + (j == k))
                for (i in use) {
                    a <- mapping[i, j]
                    d <- mapping[i, k]
                    info[a, d] <- info[a, d] - ans$score[i] * second[i]
                    info[d, a] <- info[a, d]
                }
            }
            score[normalization] <- score[normalization] - observations / full[normalization]
            diagonal <- cbind(normalization, normalization)
            info[diagonal] <- info[diagonal] - observations / full[normalization]^2
            value <- list(score = score[free], info = info[free, free, drop = FALSE])
        }
        previous <<- b
        result <<- value
        value
    }
    list(gr = function(b, ...) evaluate(b, ...)$score,
         hess = function(b, ...) evaluate(b, ...)$info)
}
