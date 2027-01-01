library(lcmm)

message("When grid search ranks starts, then only the final fit follows the requested diagnostic setting")
# Given
d <- data_lcmm
initial <- lcmm(Ydep2 ~ Time, random = ~Time, subject = "ID", data = d, computeDiscrete = FALSE)
search <- function(diagnostics) {
    set.seed(128)
    gridsearch(rep = 3, maxiter = 5, minit = initial,
               lcmm(Ydep2 ~ Time, mixture = ~Time, random = ~Time, subject = "ID",
                    ng = 2, data = d, computeDiscrete = diagnostics))
}

# When
withDiagnostics <- search(TRUE)
withoutDiagnostics <- search(FALSE)

# Then
stopifnot(identical(withDiagnostics$best, withoutDiagnostics$best),
          identical(withDiagnostics$loglik, withoutDiagnostics$loglik),
          withDiagnostics$Ydiscrete == 1, withDiagnostics$discrete_loglik < 0,
          withoutDiagnostics$Ydiscrete == 0, withoutDiagnostics$discrete_loglik == 0)
