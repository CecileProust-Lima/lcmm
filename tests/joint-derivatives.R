library(lcmm)
library(survival)

message("When Weibull risks depend on class and covariates, then the cross derivatives match finite differences")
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
common <- c(0, 0, 1)
times <- c(1.2, 2.1, 1.4, 2.3)
causes <- c(0, 1, 0, 1)
b <- c(.3, .6, .9, .2, -.3, .1, .5, -.6, .2, .8, .2, .7, -.9, 1.2)
fixed <- integer(length(b))
objective <- function(b) {
    loglikJointlcmm(b, y, x, prior, weights, numeric(4), times, causes, integer(4),
                    membership, random, effects, integer(3), common, common, integer(3),
                    -1, .5, 2, range(y), 0, 0, integer(10), 2, 2, 2, c(0, 5),
                    4, 2, 3, 10, visits, 1, 2, 1, 0, 0, 0, 0, length(b), fixed, 0, 0)
}
event <- lcmm:::weibullDerivatives(times, causes, x[cumsum(visits) - visits + 1, ],
                                    2, 1, 2, common, common, 1, 0)
der <- lcmm:::hlmeDerivatives(y, x, visits, 2, effects, random, membership,
                              0, 1, prior, weights, fixed, 0, eventModel = event)

# When
score <- der$gr(b)
info <- der$hess(b)
gradient <- numDeriv::grad(objective, b, method.args = list(d = .01))
hessian <- numDeriv::hessian(objective, b, method.args = list(d = .1))

# Then
stopifnot(max(abs(score - gradient)) < 1e-8, max(abs(info + hessian)) < 1e-7)

message("When fitting Weibull survival, then the reference likelihood is recovered")
# Given
d <- data_lcmm

# When
joint <- Jointlcmm(Ydep1 ~ Time, random = ~Time, subject = "ID",
                   survival = Surv(Tevent, Event) ~ 1, data = d)

# Then
stopifnot(joint$conv == 1, abs(joint$loglik + 3982.703892141234) < 1e-7,
          all(is.finite(joint$V)))
