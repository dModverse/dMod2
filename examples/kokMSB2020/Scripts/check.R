# The stored fits of fit.R evaluated with the current model: value, gradient and the decrease
# the full Gauss-Newton step predicts, the convergence test of trust(). Saves
# Results/check.rds, which plots.R reads.

if (!exists("obj")) source("Models/model.R")
fits <- readRDS("Results/fits.rds")

# the decrease 1/2 g^T H^+ g of the full Newton step, H^+ the pseudoinverse of the positive part
newtonDecrease <- function(gradient, hessian) {
  ev  <- eigen(hessian, symmetric = TRUE)
  pos <- ev$values > 8 * length(gradient) * .Machine$double.eps * max(abs(ev$values))
  0.5 * sum(crossprod(ev$vectors[, pos], gradient)^2 / ev$values[pos])
}

check <- do.call(rbind, parallel::mclapply(seq_len(nrow(fits)), function(i) {
  v <- obj(as.parvec(fits, i))
  data.frame(stored = fits$value[i], value = v$value, maxGradient = max(abs(v$gradient)),
             newtonDecrease = newtonDecrease(v$gradient, v$hessian))
}, mc.cores = cores))
check <- cbind(check, stopReason = fits$stopReason, iterations = fits$iterations)
summary(check$value - check$stored)
check[order(check$value)[c(1:10, seq(20, 200, by = 20))], ]

saveRDS(check, "Results/check.rds")
