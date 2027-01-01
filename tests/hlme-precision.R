library(lcmm)
message("When prior odds overflow and a class density underflows, then posterior mass follows the combined log weights")
# Given
sampleData <- data.frame(id = 1:4, y = c(0, 100, 50, -1))
parameters <- c(1000, 100, 0, 1, 1)
expected <- sum(dnorm(sampleData$y, c(0, 100, 100, 0), sqrt(2), log = TRUE)) - 2000

# When
extreme <- hlme(y ~ 1, mixture = ~1, random = ~1, subject = "id", ng = 2,
                data = sampleData, B = parameters, maxiter = 0)

# Then
stopifnot(abs(extreme$loglik - expected) < 1e-6,
          all(extreme$pprob$class == c(2, 1, 1, 2)),
          all(is.finite(extreme$pred$pred_m)))

message("When the fixed class contradicts the fitted odds, then its posterior remains one")
# Given
sampleData$known <- c(1, 2, 0, 0)

# When
known <- hlme(y ~ 1, mixture = ~1, random = ~1, subject = "id", ng = 2, prior = "known",
              data = sampleData, B = parameters, maxiter = 0)

# Then
stopifnot(known$pprob$prob1[1] == 1, known$pprob$prob2[2] == 1,
          all(is.finite(known$pred$pred_m)))

message("When the components overlap, then the fitted free parameters are stationary and the iteration budget is respected")
# Given
set.seed(982)
ns <- 240L
visits <- sample(3:7, ns, TRUE)
id <- rep(seq_len(ns), visits)
time <- runif(length(id), -1, 1)
group <- sample(c(-1, 1), ns, TRUE)
y <- group[id] * (1 + .18*time) + rnorm(ns, sd=.6)[id] + rnorm(length(id), sd=.75)
d <- data.frame(id, time, y)
start <- c(c(0, -1, 1, -.18, .18) + rnorm(5, sd=.25), .4, .8)
fit <- function(limit) hlme(y ~ time, mixture=~time, random=~1, subject="id",
                            ng=2, data=d, B=start, maxiter=limit)
objective <- function(b) loglikhlme(b, y, cbind(1, time), integer(ns), rep(1, 2*ns),
    c(1, 0), c(1, 0), c(2, 2), c(0, 0), ns, 2, 2, length(id), 1, visits, 0, 0, 0, 7, integer(7), 0, 0)

# When
limited <- fit(1)
result <- fit(80)
parameters <- unname(result$best)
parameters[6] <- result$cholesky
gradient <- numDeriv::grad(objective, parameters, method.args=list(d=.01, eps=.001))

# Then
stopifnot(limited$niter == 1, limited$conv == 2, result$conv == 1,
          abs(objective(parameters) - result$loglik) < 1e-9,
          max(abs(gradient)) < 1e-6, all(is.finite(result$V)))
