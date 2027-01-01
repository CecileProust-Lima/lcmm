library(lcmm)

message("When a linear link rescales the latent process, then derivatives include the link and class scales")
# Given
visits <- c(1L, 3L, 2L, 4L)
time <- c(.3, .1, .3, .7, .2, .5, .1, .3, .7, .8)
x <- cbind(1, time, rep(c(-1, .5, 1, .2), visits))
y <- c(.5, .2, .4, .7, .9, .4, .3, -.2, .6, .5)
prior <- c(0, 1, 0, 0)
weights <- matrix(c(.6, .4, 1, 0, .4, .6, .8, .2), 2)
membership <- c(1, 0, 1)
random <- c(1, 1, 0)
effects <- c(2, 2, 1)
latent <- c(.3, -.2, .5, -.6, .2, -.1, .8, .2, .7, -.9, .1, 1.2)
objectiveLink <- function(b) {
    logliklcmm(b, y, x, prior, weights, membership, random, effects, integer(3),
               4, 2, 3, 10, 2, visits, 0, 1, 0, length(b), .5, 0, 2, range(y),
               0, 0, 0, integer(length(b)), 0, 0)
}
linkDerivatives <- lcmm:::hlmeDerivatives(y, x, visits, 2, effects, random, membership,
                                          0, 1, prior, weights, integer(length(latent)), 0,
                                          linearLink = TRUE)

# When
linkScore <- linkDerivatives$gr(latent)
linkInfo <- linkDerivatives$hess(latent)
expectedScore <- numDeriv::grad(objectiveLink, latent, method.args = list(d = .01))
expectedHessian <- numDeriv::hessian(objectiveLink, latent, method.args = list(d = .2))

# Then
stopifnot(max(abs(linkScore - expectedScore)) < 1e-8,
          max(abs(linkInfo + expectedHessian)) < 1e-8)

message("When a trial step gives a nonpositive link scale, then the optimizer receives the failure code")
# Given
trial <- latent

# When
values <- vapply(c(0, -1), function(scale) {
    trial[length(trial)] <- scale
    objectiveLink(trial)
}, numeric(1))

# Then
stopifnot(all(values == -1e9), is.finite(objectiveLink(latent)))
