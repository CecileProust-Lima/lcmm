library(lcmm)

message("When continuous and ordinal outcomes share random effects, then QMC preserves both likelihoods")
# Given
d <- subset(data_lcmm, ID <= 30)
d$ordinal <- as.integer(d$Ydep2 > 20)
set.seed(42)

# When
mixed <- multlcmm(Ydep1 + ordinal ~ Time, random = ~1, subject = "ID",
                  link = c("linear", "thresholds"), nMC = 64, methInteg = "QMC",
                  data = d, maxiter = 0)
mixed2 <- multlcmm(Ydep1 + ordinal ~ Time, random = ~1, subject = "ID",
                   link = c("linear", "thresholds"), nMC = 64, methInteg = "QMC",
                   data = d, maxiter = 0, ng = 2, mixture = ~Time, B = mixed)

# Then
stopifnot(abs(mixed$loglik + 515.150663636326) < 1e-9,
          abs(mixed2$loglik + 657.9019258487683) < 1e-9)

message("When one marker is missing for a subject, then QMC uses distinct shared and marker effects")
# Given
mixedData <- data.frame(id = c(1, 1, 2, 3, 3, 3), time = c(0, 1, 0, 0, .5, 1),
                        y = c(NA, NA, 9, 8, 10, 11), ordinal = c(0, 1, 0, 1, 0, 1))
nodes <- qnorm(spacefillr::generate_sobol_owen_set(64, 3))
reference <- sum(vapply(split(mixedData, mixedData$id), function(subject) {
    observed <- !is.na(subject$y)
    n <- sum(observed)
    covariance <- diag(1.2^2, n) + .4^2
    likelihood <- apply(nodes, 1, function(node) {
        mu <- -.1 * subject$time + node[1]
        p <- pnorm((.5 - mu - .3 * node[3]) / .9)
        ordinal <- prod(ifelse(subject$ordinal == 0, p, 1 - p))
        if (!n) return(ordinal)
        residual <- (subject$y[observed] - 9) / 1.4 - mu[observed]
        ordinal * mvtnorm::dmvnorm(residual, sigma = covariance) / 1.4^n
    })
    log(mean(likelihood))
}, numeric(1)))

# When
mixedFit <- multlcmm(y + ordinal ~ time, random = ~1, subject = "id", data = mixedData,
                     randomY = TRUE, link = c("linear", "thresholds"), nMC = 64,
                     methInteg = "QMC", maxiter = 0, B = c(-.1, 1.2, .9, .4, .3, 9, 1.4, .5))

# Then
stopifnot(abs(mixedFit$loglik - reference) < 1e-6, all(is.finite(mixedFit$predRE$intercept)))
