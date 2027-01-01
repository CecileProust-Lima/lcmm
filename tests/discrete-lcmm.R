library(lcmm)

message("When discrete scores have negative categories, then integrated diagnostics match the scalar reference")
# Given
d <- data_lcmm
d$score <- d$Ydep2 - 25
checkFit <- function(fit, likelihood, uacv) {
    stopifnot(fit$conv == 1, abs(fit$discrete_loglik - likelihood) < 1e-6,
              abs(sum(fit$IndivContrib) - fit$discrete_loglik) < 1e-9,
              abs(fit$UACV - uacv) < 1e-7)
}

# When
full <- lcmm(score ~ Time, random = ~Time, subject = "ID", data = d,
             B = c(-1, .4, .1, .8, 0, 2))
intercept <- lcmm(score ~ Time, random = ~1, subject = "ID", data = d,
                  B = c(-1, .4, 0, 2))
diagonal <- lcmm(score ~ Time, random = ~Time, subject = "ID", data = d,
                 B = c(-1, .4, .8, 0, 2), idiag = TRUE)

# Then
checkFit(full, -4038.25327126669, 13.48435128749)
checkFit(intercept, -4155.78917909551, 13.87952724095)
checkFit(diagonal, -4041.07571370767, 13.48922162487)

message("When a slope is fixed, then the numerical fallback preserves the discrete diagnostics")
# Given
initial <- c(-1, .4, .1, .8, 0, 2)

# When
fixed <- lcmm(score ~ Time, random = ~Time, subject = "ID", data = d,
              B = initial, posfix = 1)

# Then
checkFit(fixed, -4041.49321863590, 13.49151680755)
