library(lcmm)

message("When posterior nodes are generated, then the next seeded draws are unchanged")
# Given
set.seed(128)
expected <- runif(8)
set.seed(128)
before <- .Random.seed

# When
nodes <- lcmm:::posteriorDraws(5L, 2L, TRUE)
after <- .Random.seed
actual <- runif(8)

# Then
stopifnot(identical(before, after), identical(actual, expected),
          identical(nodes[c(2, 4), ], -nodes[c(1, 3), ]))

message("When there is only one node, then antithetic sampling leaves it unpaired")
# Given
set.seed(41)
expected <- qnorm(runif(2))
set.seed(41)

# When
single <- lcmm:::posteriorDraws(1L, 2L, TRUE)

# Then
stopifnot(identical(as.vector(single), expected), identical(dim(single), c(1L, 2L)))

message("When mixed markers are fitted twice with the same seed, then predictions and subsequent draws agree")
# Given
d <- subset(data_lcmm, ID <= 10)
d$ordinal <- as.integer(d$Ydep2 > 20)
fit <- function(method) {
    set.seed(128)
    model <- multlcmm(Ydep1 + ordinal ~ Time, random = ~1, subject = "ID",
                      randomY = TRUE, link = c("linear", "thresholds"), nMC = 32,
                      methInteg = method, data = d, maxiter = 0,
                      B = c(-.1, 1.2, .9, .4, .3, 9, 1.4, .5))
    list(ll = model$loglik, predictions = model$predRE, seed = .Random.seed, draws = runif(5))
}

# When
methods <- c("MCO", "MCA", "QMC")
first <- lapply(methods, fit)
second <- lapply(methods, fit)

# Then
stopifnot(identical(first, second), all(vapply(first, function(x)
    is.finite(x$ll) && all(is.finite(x$predictions$intercept)), logical(1))))
