# The value of `expr`, saved to the .rds `file` on the first call and read from it afterwards;
# delete the file to compute it again.
cached <- function(file, expr) {
  if (file.exists(file)) return(readRDS(file))
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  value <- expr
  saveRDS(value, file)
  value
}

emModel <- c("design", "prdfn", "errfn", "data")

# An em() fit saved without the model parts, with the parts restored by an evaluation at the
# estimates.
restoreEm <- function(f, obj, random, control = list()) {
  if (is.character(f)) f <- readRDS(f)
  f[emModel] <- em(obj, random, f$argument, control = modifyList(control, list(trustControl = list(iterlim = 0))),
                   verbose = FALSE)[emModel]
  f
}

# A fit of em() or, with `fit = msem`, of msem() cached without the model parts.
cachedEm <- function(file, obj, random, start, control = list(), ..., fit = em) {
  f <- cached(file, {
    f <- fit(obj, random, start, control = control, ...)
    f[emModel] <- NULL
    f
  })
  restoreEm(f, obj, random, control)
}
