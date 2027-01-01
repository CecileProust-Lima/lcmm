library(lcmm)
library(survival)

message("When visit counts vary, then Gaussian likelihoods match the inverse-based reference")
# Given
d <- subset(data_lcmm, ID <= 30)
reference <- c(-332.75457974157058, -524.53264604430092,
               -829.66891354275629, -1307.55373444230759)

# When
h <- hlme(Ydep1 ~ Time, random = ~Time, subject = "ID", data = d, maxiter = 0)
l <- lcmm(Ydep2 ~ Time, random = ~Time, subject = "ID", data = d, maxiter = 0)
m <- multlcmm(Ydep1 + Ydep2 ~ Time, random = ~Time, subject = "ID",
              data = d, maxiter = 0)
j <- Jointlcmm(Ydep1 ~ Time, random = ~Time, subject = "ID",
               survival = Surv(Tevent, Event) ~ 1, data = d, maxiter = 0)

# Then
stopifnot(max(abs(c(h$loglik, l$loglik, m$loglik, j$loglik) - reference)) < 1e-9)

message("When adding a second class, then shared and class-specific covariances give the reference likelihoods")
# Given
reference <- c(-334.0136383771867, -529.7880562454777,
               -835.0658806113942, -1326.114569068393)

# When
h2 <- hlme(Ydep1 ~ Time, random = ~1, subject = "ID", data = d, maxiter = 0,
           ng = 2, mixture = ~Time, nwg = TRUE, B = c(.2, 8, 9, -.2, .1, 1, .6, 2))
l2 <- lcmm(Ydep2 ~ Time, random = ~Time, subject = "ID", data = d,
           maxiter = 0, ng = 2, mixture = ~Time, B = l)
m2 <- multlcmm(Ydep1 + Ydep2 ~ Time, random = ~Time, subject = "ID",
               data = d, maxiter = 0, ng = 2, mixture = ~Time, B = m)
j2 <- Jointlcmm(Ydep1 ~ Time, random = ~Time, subject = "ID",
                survival = Surv(Tevent, Event) ~ 1, data = d, maxiter = 0,
                ng = 2, mixture = ~Time, B = j)

# Then
stopifnot(max(abs(c(h2$loglik, l2$loglik, m2$loglik, j2$loglik) - reference)) < 1e-9)

message("When residual variance is zero and covariance is singular, then the likelihood returns the failure code")
# Given
parameters <- c(9, .2, 1, 0)

# When
singular <- hlme(Ydep1 ~ Time, random = ~1, subject = "ID",
                 data = d, maxiter = 0, B = parameters)

# Then
stopifnot(singular$loglik == -1e9)

message("When hlme converges on paquid, then estimates and standard errors match the original fit")
# Given
visits <- transform(paquid, t = (age - 65) / 10)
estimates <- c(30.53962378, -2.91886364, 16.50338890, -12.64808277, 12.59122216, 2.47775690)
errors <- c(.27343715, .20914154, .34646491, .21989333, .08493889, .05064894)

# When
fit <- hlme(MMSE ~ t, random = ~t, subject = "ID", data = visits,
            B = c(27, -1, 4, 0, 1, 3))

# Then
stopifnot(fit$conv == 1, abs(fit$loglik + 5758.16447179529) < 1e-7,
          max(abs(fit$best - estimates)) < 1e-5,
          max(abs(sqrt(diag(VarCov(fit))) - errors)) < 1e-4)
