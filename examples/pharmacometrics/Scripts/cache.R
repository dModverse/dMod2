# Fits are saved in Results/<key>.rds and read from there when present; delete a file to fit
# again.
cached <- function(key, expr) {
  file <- file.path("Results", paste0(key, ".rds"))
  if (file.exists(file)) return(readRDS(file))
  x <- expr
  saveRDS(x, file)
  x
}

# A fit of em() or, with `fit = msem`, of msem() saved without the model, which an evaluation at
# the saved estimates restores.
cachedEm <- function(key, obj, random, start, control = list(), ..., fit = em) {
  model <- c("design", "prdfn", "errfn", "data")
  f <- cached(key, { f <- fit(obj, random, start, control = control, ...); f[model] <- NULL; f })
  restore <- modifyList(control, list(trustControl = list(iterlim = 0), boundary = FALSE))
  f[model] <- em(obj, random, f, control = restore, verbose = FALSE)[model]
  f
}
