# The result saved in `file` by `script`. A missing file is computed first, by sourcing the script
# in `root` into `envir`. The attribute "stamp" of a result holds the md5 of the files it was
# computed from, relative to `root`: the directory of the script, or the root of an example
# project, whose scripts run from there. A file that changed since warns.
stored <- function(file, script, envir = parent.frame(), root = dirname(script)) {
  if (!file.exists(file)) {
    owd <- setwd(root)
    on.exit(setwd(owd))
    source(if (root == dirname(script)) basename(script) else script, local = envir)
    setwd(owd)
    on.exit()
  }
  x <- readRDS(file)
  md5 <- attr(x, "stamp")$md5
  if (is.null(md5)) {
    warning(sprintf("%s has no stamp", basename(file)), call. = FALSE)
    return(x)
  }
  now <- tools::md5sum(file.path(root, names(md5)))
  changed <- names(md5)[is.na(now) | now != md5]
  if (length(changed))
    warning(sprintf("%s was computed from an earlier version of %s", basename(file),
                    paste(changed, collapse = ", ")), call. = FALSE)
  x
}
