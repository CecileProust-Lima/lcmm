library(lcmm)

message("When markers are missing and random intercepts differ, then the transformed derivatives match finite differences")
# Given
visits <- c(1L, 3L, 2L, 4L)
time <- c(.3, .1, .3, .7, .2, .5, .1, .3, .7, .8)
x <- cbind(1, time, rep(c(-1, .5, 1, .2), visits))
y <- c(.5, .2, .4, .7, .9, .4, .3, -.2, .6, .5)
prior <- c(0, 1, 0, 0)
weights <- matrix(c(.6, .4, 1, 0, .4, .6, .8, .2), 2)
membership <- c(1, 0, 0)
random <- c(1, 1, 0)
effects <- c(2, 2, 0)
counts <- cbind(c(1, 2, 0, 2), c(0, 1, 2, 2))
contrast <- c(0, 0, 1)
b <- c(.3, .6, .9, .2, -.3, .1, .5, -.6, .8, .9, .2, .7, -.9, 1.2, .3, .8)
fixed <- integer(length(b))
objective <- function(b) {
    loglikmultlcmm(b, y, x, prior, weights, membership, random, effects, integer(3),
                   contrast, 2, 4, 2, 3, 10, 2, counts, 0, 1, 0, 2, length(b),
                   c(.5, .5), c(0, 0), c(2, 2), rep(range(y), 2), 0, integer(10),
                   integer(2), fixed, 0, 0, 3, 0, 0, 0, 1)
}
der <- lcmm:::multDerivatives(y, x, counts, 2, effects, random, membership,
                              contrast, 0, 1, TRUE, prior, weights, fixed, 0)

# When
score <- der$gr(b)
info <- der$hess(b)
gradient <- numDeriv::grad(objective, b, method.args = list(d = .01))
hessian <- numDeriv::hessian(objective, b, method.args = list(d = .1))

# Then
stopifnot(max(abs(score - gradient)) < 1e-8, max(abs(info + hessian)) < 1e-7)

message("When fitting two linear markers, then the reference likelihood is recovered")
# Given
d <- data_lcmm

# When
multi <- multlcmm(Ydep1 + Ydep2 ~ Time, random = ~Time, subject = "ID", data = d)

# Then
stopifnot(multi$conv == 1, abs(multi$loglik + 7073.422699726512) < 1e-7,
          all(is.finite(multi$V)))
