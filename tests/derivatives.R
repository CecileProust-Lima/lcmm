library(lcmm)

message("When class scales, priors and fixed coefficients coexist, then the score and observed information match numerical derivatives")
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
parameters <- c(.3, -.2, .1, .5, -.6, .2, -.1, .8, .2, .7, -.9, 1.2)
fixed <- seq_along(parameters) %in% c(4, 9)
b <- parameters[!fixed]
objective <- function(b) {
    loglikhlme(b, y, x, prior, weights, membership, random, effects, integer(3),
               4, 2, 3, 10, 2, visits, 0, 1, 0, length(b), fixed, sum(fixed), parameters[fixed])
}
derivatives <- lcmm:::hlmeDerivatives(y, x, visits, 2, effects, random, membership,
                                      0, 1, prior, weights, fixed, parameters[fixed])

# When
info <- derivatives$hess(b)
score <- derivatives$gr(b)
numericalScore <- numDeriv::grad(objective, b, method.args = list(d = .01))
numericalHessian <- numDeriv::hessian(objective, b, method.args = list(d = .2))

# Then
stopifnot(max(abs(score - numericalScore)) < 1e-8,
          max(abs(info + numericalHessian)) < 1e-7)

message("When fitting two classes with shared effects, then estimates and class probabilities agree with the reference")
# Given
start <- c(.11, -.74, -.07, 20.71, 29.39, -1, .13, 2.45, -.29, 4.5, .36, .79, .97)
reference <- c(.10518330, -.73939213, -.06818259, 20.70603870, 29.39251234, -1.00426127,
               .13101924, 2.45176707, -.28770137, 4.50086670, .35983668, .79337600, .96808089)

# When
model <- hlme(Y ~ Time * X1, mixture = ~Time, random = ~Time, classmb = ~X2 + X3,
              subject = "ID", ng = 2, data = data_hlme, B = start)

# Then
stopifnot(model$conv == 1, abs(model$loglik + 773.8207850695) < 1e-7,
          max(abs(model$best - reference)) < 1e-5,
          max(abs(rowSums(model$pprob[, 3:4]) - 1)) < 1e-10)

message("When diagonal random effects share a covariance across three classes, then the Hessian follows the updated parameters")
# Given
diagonal <- c(.1, -.1, .3, .2, .4, -.1, .7, .2, -.3, .5, -.5, .8, .9, 1.1)
classWeights <- matrix(1, 3, 4)
objectiveDiagonal <- function(b) {
    loglikhlme(b, y, x, integer(4), classWeights, membership, random, effects, integer(3),
               4, 3, 3, 10, 2, visits, 1, 0, 0, length(b), integer(length(b)), 0, 0)
}
diagDeriv <- lcmm:::hlmeDerivatives(y, x, visits, 3, effects, random, membership,
                                    1, 0, integer(4), classWeights, integer(length(diagonal)), 0)

# When
initial <- diagDeriv$gr(diagonal)
diagonal[1] <- -.3
updated <- diagDeriv$gr(diagonal)
updatedInfo <- diagDeriv$hess(diagonal)

# Then
stopifnot(!identical(initial, updated),
          max(abs(updated - numDeriv::grad(objectiveDiagonal, diagonal, method.args = list(d = .01)))) < 1e-8,
          max(abs(updatedInfo + numDeriv::hessian(objectiveDiagonal, diagonal, method.args = list(d = .2)))) < 1e-7)
