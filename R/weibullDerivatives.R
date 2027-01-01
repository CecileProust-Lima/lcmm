weibullDerivatives <- function(time, cause, x, ng, nprob, risk, common, specific,
                                nvar, logscale) {
    ns <- length(time)
    events <- length(risk)
    hazardWidth <- ifelse(risk == 0, 2 * ng, ifelse(risk == 2, ng + 1, 2))
    offset <- cumsum(hazardWidth) - hazardWidth
    count <- sum(hazardWidth) + nvar
    indices <- nprob + seq_len(count)
    logTime <- log(time)
    observedEvents <- outer(cause, seq_len(events), "==") * 1
    specific <- matrix(specific, events, byrow = TRUE)
    covariates <- array(0L, c(events, ng, ncol(x)))
    cursor <- sum(hazardWidth)
    for (j in which(colSums(specific) > 0)) {
        for (k in which(specific[, j] > 0)) {
            width <- if (specific[k, j] == 2) ng else 1L
            covariates[k, , j] <- cursor + seq_len(width)
            cursor <- cursor + width
            if (common[j]) {
                covariates[, , j] <- rep(covariates[k, , j], each = events)
                break
            }
        }
    }
    if (cursor != count) return(NULL)

    terms <- function(full) {
        b <- full[indices]
        data <- array(0, c(ns, ng, count + 1L))
        pieces <- vector("list", events * ng)
        for (k in seq_len(events)) for (g in seq_len(ng)) {
            a <- offset[k] + 1L + if (risk[k] == 0) 2L * (g - 1L) else 0L
            h <- a + 1L
            observed <- observedEvents[, k]
            eta <- numeric(ns)
            slope <- matrix(0, ns, count)
            if (risk[k] == 2 && g < ng) {
                eta[] <- b[h + g]
                slope[, h + g] <- 1
            }
            cols <- which(covariates[k, g, ] != 0)
            if (length(cols)) {
                positions <- covariates[k, g, cols]
                predictors <- x[, cols, drop = FALSE]
                slope[, positions] <- predictors
                eta <- eta + drop(predictors %*% b[positions])
            }

            # The two Weibull parameterizations put the scale on different sides of the power.
            if (logscale) {
                shape <- exp(b[h])
                logCum <- b[a] + shape * logTime + eta
                slope[, a] <- 1
                slope[, h] <- shape * logTime
                shapeScore <- 1
                second <- list(aa = 0, ah = 0, hh = slope[, h], shape = 0)
            } else {
                shape <- b[h]^2
                logBase <- 2 * log(abs(b[a])) + logTime
                logCum <- shape * logBase + eta
                slope[, a] <- 2 * shape / b[a]
                slope[, h] <- 2 * b[h] * logBase
                shapeScore <- 2 / b[h]
                second <- list(aa = -2 * shape / b[a]^2, ah = 4 * b[h] / b[a],
                               hh = 2 * logBase, shape = -2 / shape)
            }
            cumulative <- exp(logCum)
            data[, g, 1] <- data[, g, 1] + observed * (logCum + log(shape) - logTime) - cumulative
            score <- slope * (observed - cumulative)
            score[, h] <- score[, h] + observed * shapeScore
            data[, g, -1] <- data[, g, -1] + score
            pieces[[(k - 1L) * ng + g]] <- list(g = g, a = a, h = h, slope = slope,
                cumulative = cumulative, observed = observed, second = second)
        }

        information <- function(post) {
            info <- matrix(0, count, count)
            for (part in pieces) {
                w <- post[, part$g]
                a <- part$a
                h <- part$h
                delta <- w * (part$cumulative - part$observed)
                info <- info + crossprod(part$slope, part$slope * (w * part$cumulative))
                info[a, a] <- info[a, a] + sum(delta * part$second$aa)
                info[a, h] <- info[h, a] <- info[a, h] + sum(delta * part$second$ah)
                info[h, h] <- info[h, h] + sum(delta * part$second$hh - w * part$observed * part$second$shape)
            }
            info
        }
        list(data = data, information = information)
    }
    list(count = count, indices = indices, terms = terms)
}
