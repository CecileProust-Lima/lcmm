library(lcmm)

message("When I-splines include knots and a fixed coefficient, then both derivatives match numerical differentiation")
# Given
visits <- c(3, 2, 3)
y <- c(0, .5, 1, .2, .7, .3, .4, .9)
x <- cbind(1, c(.1, .3, .4, .2, .7, .6, .4, .2))
knots <- c(0, .5, 1)
full <- c(-.3, .8, .1, .5, -.4, .6, .3, .7, .8)
fixed <- seq_along(full) == 3
b <- full[!fixed]
der <- lcmm:::splineDerivatives(y, x, visits, c(1, 1), c(1, 1), 0, knots, fixed, full[fixed])
objective <- function(b) {
    logliklcmm(b, y, x, integer(3), rep(1, 3), integer(2), c(1, 1), c(1, 1), integer(2),
               3, 1, 2, 8, 2, visits, 0, 0, 0, length(b), .5, 2, 3, knots, 0, 1, 0,
               fixed, 1, full[fixed])
}

# When
g <- numDeriv::grad(objective, b, method.args=list(d=.01))
h <- numDeriv::hessian(objective, b, method.args=list(d=.05))

# Then
stopifnot(max(abs(g - der$gr(b))) < 1e-8, max(abs(h + der$hess(b))) < 1e-6)

message("When repeated integer outcomes use nonlinear links, then full fits reproduce the reference likelihoods")
# Given
d <- data_lcmm

# When
beta <- lcmm(Ydep2 ~ Time, random=~Time, subject="ID", data=d, link="beta")
spline <- lcmm(Ydep2 ~ Time, random=~Time, subject="ID", data=d, link="5-quant-splines")

# Then
stopifnot(beta$conv == 1, spline$conv == 1,
          abs(beta$loglik + 3999.586798307714) < 1e-6,
          abs(spline$loglik + 3998.751619936555) < 1e-6,
          abs(beta$UACV - 13.328050252172) < 1e-5,
          abs(spline$UACV - 13.329078016707) < 1e-4,
          abs(sum(beta$IndivContrib) - beta$discrete_loglik) < 1e-9,
          abs(sum(spline$IndivContrib) - spline$discrete_loglik) < 1e-9)

message("When a Beta response has fractional values, then it retains the continuous likelihood")
# Given
d$y <- d$Ydep2 + d$Time / 10

# When
continuous <- lcmm(y ~ Time, random=~Time, subject="ID", data=d, link="beta")

# Then
stopifnot(continuous$conv == 1, continuous$Ydiscrete == 0,
          abs(continuous$loglik + 4000.407840927576) < 1e-6)

message("When a Beta curvature probe leaves the domain, then the optimizer covariance is retained")
# Given
fit <- list(b=c(1, 2), v=c(2, 0, 3))
quadratic <- function(b, center) -sum((b-center)^2)
boundary <- function(b) if (b[1] > 1) -1e9 else quadratic(b, fit$b)

# When
valid <- lcmm:::betaCovariance(fit, quadratic, center=fit$b)
invalid <- lcmm:::betaCovariance(fit, boundary)

# Then
stopifnot(max(abs(valid - c(.5, 0, .5))) < 1e-8, identical(invalid, fit$v))
