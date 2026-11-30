# as.parframe of a parlist

    Code
      .canonDput(as.parframe(fits))
    Output
      structure(list(index = c(3L, 4L, 1L), value = c(1, 2, 3), converged = c(TRUE, 
      FALSE, TRUE), iterations = c(3L, 10L, 5L), stopReason = c("gradient", 
      "iterlim", "gradient"), neval = c(4L, NA, 7L), iterations.first = c(NA, 
      NA, 2L), iterations.second = c(NA, NA, 3L), elapsed = c(NA, NA, 
      0.5), a = c(2, 5, 1), b = c(3, NA, 2), c = c(NA, 9, NA)), class = c("parframe", 
      "data.frame"), metanames = c("index", "value", "converged", "iterations", 
      "stopReason", "neval", "iterations.first", "iterations.second", 
      "elapsed"), parameters = c("a", "b", "c"), row.names = c(NA, 
      3L), run = "r1")

---

    Code
      .canonDput(as.parframe(fits, sortBy = "iterations"))
    Output
      structure(list(index = c(3L, 1L, 4L), value = c(1, 3, 2), converged = c(TRUE, 
      TRUE, FALSE), iterations = c(3L, 5L, 10L), stopReason = c("gradient", 
      "gradient", "iterlim"), neval = c(4L, 7L, NA), iterations.first = c(NA, 
      2L, NA), iterations.second = c(NA, 3L, NA), elapsed = c(NA, 0.5, 
      NA), a = c(2, 1, 5), b = c(3, 2, NA), c = c(NA, NA, 9)), class = c("parframe", 
      "data.frame"), metanames = c("index", "value", "converged", "iterations", 
      "stopReason", "neval", "iterations.first", "iterations.second", 
      "elapsed"), parameters = c("a", "b", "c"), row.names = c(NA, 
      3L), run = "r1")

# subsetting a parvec

    Code
      .canonDput(unclass(x[c("b", "c")]))
    Output
      structure(c(b = 2, c = 3), deriv = structure(c(0, 0, 2, 0), dim = c(2L, 
      2L), dimnames = list(c("b", "c"), c("u", "v"))))

---

    Code
      .canonDput(unclass(x["a", drop = TRUE]))
    Output
      structure(c(a = 1), deriv = structure(1, dim = c(1L, 1L), dimnames = list(
          "a", "u")))

# renaming a datalist renames the grid

    Code
      .canonDput(dl)
    Output
      structure(list(lo = structure(list(name = c("A", "B", "A", "B"
      ), time = c(0L, 0L, 1L, 1L), value = 1:4, sigma = c(0.5, 0.5, 
      0.5, 0.5), lloq = c(-Inf, -Inf, 3.5, -Inf)), class = "data.frame", row.names = c(NA, 
      4L)), hi = structure(list(name = c("A", "B", "A", "B"), time = c(0L, 
      0L, 1L, 1L), value = 5:8, sigma = c(0.5, 0.5, 0.5, 0.5), lloq = c(-Inf, 
      -Inf, 3.5, -Inf)), class = "data.frame", row.names = 5:8)), class = c("datalist", 
      "list"), condition.grid = structure(list(dose = c(1, 2)), row.names = c("lo", 
      "hi"), class = "data.frame"))

---

    Code
      .canonDput(attr(dl, "condition.grid"))
    Output
      structure(list(condition = "X"), class = "data.frame", row.names = "X")

# c() of datalists combines the grids

    Code
      .canonDput(c(d, e))
    Output
      structure(list(`1` = structure(list(name = c("A", "B", "A", "B"
      ), time = c(0L, 0L, 1L, 1L), value = 1:4, sigma = c(0.5, 0.5, 
      0.5, 0.5), lloq = c(-Inf, -Inf, 3.5, -Inf)), class = "data.frame", row.names = c(NA, 
      4L)), `2` = structure(list(name = c("A", "B", "A", "B"), time = c(0L, 
      0L, 1L, 1L), value = 5:8, sigma = c(0.5, 0.5, 0.5, 0.5), lloq = c(-Inf, 
      -Inf, 3.5, -Inf)), class = "data.frame", row.names = 5:8), C3 = structure(list(
          name = "A", time = 0, value = 9, sigma = 1, lloq = -Inf), class = "data.frame", row.names = 1L)), class = c("datalist", 
      "list"), condition.grid = structure(list(dose = c(1, 2, NA), 
          condition = c(NA, NA, "C3")), row.names = c("1", "2", "C3"
      ), class = "data.frame"))

---

    Code
      .canonDput(c(d[1], d[2]))
    Output
      structure(list(`1` = structure(list(name = c("A", "B", "A", "B"
      ), time = c(0L, 0L, 1L, 1L), value = 1:4, sigma = c(0.5, 0.5, 
      0.5, 0.5), lloq = c(-Inf, -Inf, 3.5, -Inf)), class = "data.frame", row.names = c(NA, 
      4L)), `2` = structure(list(name = c("A", "B", "A", "B"), time = c(0L, 
      0L, 1L, 1L), value = 5:8, sigma = c(0.5, 0.5, 0.5, 0.5), lloq = c(-Inf, 
      -Inf, 3.5, -Inf)), class = "data.frame", row.names = 5:8)), class = c("datalist", 
      "list"), condition.grid = structure(list(dose = c(1, 2)), row.names = c("1", 
      "2"), class = "data.frame"))

