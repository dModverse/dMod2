# Stoichiometric coefficients of one side of a reaction, a sum of terms
# `species` or `<numeric expression>*species`, named by species in order of appearance
.sideCoefficients <- function(side) {
  side <- trimws(side)
  if (!nzchar(side) || side == "0") return(numeric(0))
  terms <- function(e) {
    if (is.call(e) && identical(e[[1]], quote(`+`)) && length(e) == 3L)
      return(c(terms(e[[2]]), terms(e[[3]])))
    list(e)
  }
  out <- numeric(0)
  for (t in terms(str2lang(side))) {
    coef <- 1
    if (is.call(t) && identical(t[[1]], quote(`*`))) {
      coef <- t[[2]]
      t <- t[[3]]
    }
    if (!is.name(t) || length(all.vars(coef)) || identical(t, quote(pi)))
      stop("'", side, "' is not a sum of terms 'coefficient*species'.", call. = FALSE)
    nm <- as.character(t)
    out[nm] <- sum(out[nm], eval(coef, baseenv()), na.rm = TRUE)
  }
  out
}


#' Symbols in Expressions
#'
#' Returns the distinct variables of character expressions in order of first
#' appearance. Function names, argument names and the constant `pi` are not
#' variables.
#'
#' @param char Character vector of expressions. Entries `"0"` are skipped.
#' @param exclude Character vector of symbols to drop. Default `NULL`.
#' @return Character vector of the symbols, `NULL` if `char` is `NULL`.
#' @seealso [replaceSymbols()]
#' @examples
#' getSymbols(c("k1*A/(Km + A)", "exp(-k2*time)"))
#' getSymbols("k1*A + k2*B", exclude = "A")
#' @export
getSymbols <- function(char, exclude = NULL) {
  if (is.null(char)) return(NULL)
  pd <- utils::getParseData(parse(text = char[!char %in% "0"], keep.source = TRUE))
  out <- unique(pd$text[pd$token == "SYMBOL"])
  out[!out %in% c("pi", exclude)]
}


#' Replace Symbols in Expressions
#'
#' Substitutes symbols in character expressions. A replacement that is not a
#' single symbol, a non-negative number, a function call or already bracketed
#' is put in parentheses, so `x/a` with `a = "b+c"` becomes `x/(b+c)`. Only
#' variables are replaced, not function names, argument names or list
#' elements; the remaining text is unchanged.
#'
#' @param what Character vector, the symbols to replace.
#' @param by Character or numeric vector, the replacements, recycled to the
#'   length of `what`.
#' @param x Character vector of expressions, one per element. Names and
#'   attributes are kept; `NA` and `"0"` are returned unchanged.
#' @return `x` with the symbols replaced.
#' @examples
#' replaceSymbols("a", "b+c", c(r1 = "x/a", r2 = "exp(a)*a^2"))
#' replaceSymbols(c("a", "b"), c("b", "a"), "a - b")
#' @export
replaceSymbols <- function(what, by, x) {
  if (!length(x) || !length(what)) return(x)
  by <- rep(as.character(by), length.out = length(what))
  names(by) <- what

  todo <- which(!is.na(x) & x != "0")
  if (!length(todo)) return(x)

  bracketed <- vapply(by, .bracketCompound, character(1))
  src <- gsub("\t", " ", unclass(x)[todo])
  if (any(grepl("\n", src, fixed = TRUE)))
    stop("replaceSymbols(): expressions must be single lines.", call. = FALSE)
  pd <- utils::getParseData(parse(text = src, keep.source = TRUE))
  pd <- pd[pd$terminal, c("line1", "col1", "col2", "token", "text")]
  pd <- pd[order(pd$line1, pd$col1), ]
  # the name after `$` or `@` is an element, not a variable
  before <- c("", pd$token[-nrow(pd)])
  next_  <- c(pd$token[-1], "")
  isHit  <- pd$token == "SYMBOL" & pd$text %in% what & !before %in% c("'$'", "'@'")
  # a symbol that is the whole expression or alone in parentheses needs no bracket
  single   <- pd$line1 %in% which(tabulate(pd$line1, length(src)) == 1L)
  pd$alone <- single | (before == "'('" & next_ == "')'")
  hit <- pd[isHit, ]

  out <- src
  for (ln in unique(hit$line1)) {
    h <- hit[hit$line1 == ln, ]
    s <- src[ln]
    for (k in rev(seq_len(nrow(h))))
      s <- paste0(substr(s, 1, h$col1[k] - 1),
                  if (h$alone[k]) by[[h$text[k]]] else bracketed[[h$text[k]]],
                  substr(s, h$col2[k] + 1, nchar(s)))
    out[ln] <- s
  }
  x[todo] <- out
  x
}

# A replacement that binds as one operand stays as it is, anything else is
# bracketed.
.bracketCompound <- function(expr) {
  e <- tryCatch(parse(text = expr, keep.source = FALSE), error = function(err) NULL)
  if (length(e) != 1L) return(expr)
  e <- e[[1]]
  if (is.name(e) || (is.numeric(e) && e >= 0)) return(expr)
  if (is.call(e) && is.name(e[[1]])) {
    fn <- as.character(e[[1]])
    if (fn == "(" || grepl("^[A-Za-z.][A-Za-z0-9._]*$", fn)) return(expr)
  }
  paste0("(", expr, ")")
}


#' Substitute Earlier Entries into Later Ones
#'
#' Replaces the name of each entry in all later entries by the entry in
#' parentheses, so that no entry depends on an earlier name, e.g. for steady
#' state expressions.
#'
#' @param variables Named character vector.
#' @return Named character vector of the same length as `variables`.
#' @examples resolveRecurrence(c(A = "k1*B/k2", C = "A*k3+k4", D="A*C*k5"))
#' @export
resolveRecurrence <- function (variables) {
  if(length(variables) > 1) {
    for (i in 1:(length(variables) - 1)) {
      newvariables <- c(variables[1:i], 
                        unlist(replaceSymbols(names(variables)[i],
                                              paste("(", variables[i], ")", sep = ""), 
                                              variables[(i + 1):length(variables)])))
      names(newvariables) <- names(variables)
      variables <- newvariables
    }
  }
  
  return(variables)
}









## ---- exponential wraps -----------------------------------------------------------------------

## TRUE if `e` is the symbol `sym`, possibly in redundant parentheses.
.isBare <- function(e, sym) {
  while (is.call(e) && length(e) == 2L && identical(e[[1L]], as.name("("))) e <- e[[2L]]
  is.name(e) && identical(e, sym)
}

## TRUE if `sym` occurs in `e` once, as a summand with sign + and coefficient 1: `sym`, `a + sym`,
## `(sym + a) - b`.
.isSummand <- function(e, sym) {
  if (sum(all.names(e) == as.character(sym)) != 1L) return(FALSE)
  repeat {
    if (.isBare(e, sym)) return(TRUE)
    if (!is.call(e)) return(FALSE)
    head <- e[[1L]]
    if (identical(head, as.name("(")) || (identical(head, as.name("+")) && length(e) == 2L)) {
      e <- e[[2L]]; next
    }
    if (identical(head, as.name("+")) && length(e) == 3L) {
      e <- if (as.character(sym) %in% all.names(e[[2L]])) e[[2L]] else e[[3L]]; next
    }
    if (identical(head, as.name("-")) && length(e) == 3L && as.character(sym) %in% all.names(e[[2L]])) {
      e <- e[[2L]]; next
    }
    return(FALSE)
  }
}

## The base b of `e` when `e` is b^(...) with `sym` in the exponent: `exp()` (b = e), `exp10()`,
## a numeric literal `b^`; bare `sym` in the exponent, or with `summand` also as a summand. NA else.
.wrapBase <- function(e, sym, summand = FALSE) {
  if (!is.call(e)) return(NA_real_)
  head <- e[[1L]]
  inside <- function(x) if (summand) .isSummand(x, sym) else .isBare(x, sym)
  if (length(e) == 2L && inside(e[[2L]])) {
    if (identical(head, as.name("exp"))) return(exp(1))
    if (identical(head, as.name("exp10"))) return(10)
  }
  if (length(e) == 3L && identical(head, as.name("^")) && is.numeric(e[[2L]]) && length(e[[2L]]) == 1L &&
      inside(e[[3L]])) return(e[[2L]])
  NA_real_
}

## Per symbol of `ids` the base b if every occurrence in the expressions `eqs` (character, or a list
## of them) is in a wrap b^(...) of one numeric base; NA for a linear or mixed occurrence, or none.
.wrapBases <- function(eqs, ids, summand = FALSE) {
  seen <- setNames(vector("list", length(ids)), ids)
  walk <- function(e, skip) {
    if (is.name(e)) {
      s <- as.character(e)
      if (s %in% ids && !s %in% skip) seen[[s]] <<- c(seen[[s]], NA_real_)
      return(invisible())
    }
    if (!is.call(e)) return(invisible())
    for (s in .setdiff(.intersect(all.names(e), ids), skip)) {
      b <- .wrapBase(e, as.name(s), summand)
      if (is.na(b)) next
      seen[[s]] <<- c(seen[[s]], b)
      skip <- c(skip, s)
    }
    for (x in as.list(e)[-1L]) walk(x, skip)
    invisible()
  }
  for (rhs in unlist(lapply(eqs, function(v) as.character(unclass(v))))) {
    if (is.na(rhs) || !is.na(suppressWarnings(as.numeric(rhs)))) next
    walk(str2lang(rhs), character(0))
  }
  vapply(ids, function(s) {
    u <- unique(seen[[s]])
    if (length(u) == 1L) u else NA_real_
  }, 0)
}


## Signs of rate expressions ---------------------------------------------------

# Internal: `e` (a call, symbol or number) as a list of terms `list(sign, expr)`
# whose signed sum is `e`, each `expr` nonnegative for nonnegative symbols.
# Stops where the sign of a part cannot be decided.
.signedTerms <- function(e) {
  term  <- function(s, x) list(list(sign = s, expr = x))
  flip  <- function(ts) lapply(ts, function(t) { t$sign <- -t$sign; t })
  undecided <- function() stop("the sign of ", paste(deparse(e), collapse = ""),
                               " cannot be decided", call. = FALSE)
  if (is.numeric(e)) {
    if (length(e) != 1L || is.na(e)) undecided()
    if (e == 0) return(list())
    return(term(sign(e), abs(e)))
  }
  if (is.symbol(e)) return(term(1, e))
  if (!is.call(e)) undecided()
  if (!length(all.vars(e))) {
    v <- tryCatch(eval(e, baseenv()), error = function(err) NA_real_)
    if (is.numeric(v) && length(v) == 1L && is.finite(v)) return(.signedTerms(v))
  }
  f <- as.character(e[[1L]]); a <- as.list(e)[-1L]
  if (f == "(") return(.signedTerms(a[[1L]]))
  if (f == "+") return(if (length(a) == 1L) .signedTerms(a[[1L]])
                       else c(.signedTerms(a[[1L]]), .signedTerms(a[[2L]])))
  if (f == "-") return(if (length(a) == 1L) flip(.signedTerms(a[[1L]]))
                       else c(.signedTerms(a[[1L]]), flip(.signedTerms(a[[2L]]))))
  if (f == "*") {
    A <- .signedTerms(a[[1L]]); B <- .signedTerms(a[[2L]])
    if (length(A) * length(B) > 1e4) undecided()
    out <- list()
    for (x in A) for (y in B)
      out[[length(out) + 1L]] <- list(sign = x$sign * y$sign, expr = call("*", x$expr, y$expr))
    return(out)
  }
  if (f == "/") {
    B <- .signedTerms(a[[2L]])
    if (!length(B) || length(unique(vapply(B, `[[`, 0, "sign"))) != 1L) undecided()
    den <- if (B[[1L]]$sign > 0) a[[2L]] else call("-", a[[2L]])
    if (!(is.call(den) && identical(den[[1L]], as.name("(")))) den <- call("(", den)
    return(lapply(.signedTerms(a[[1L]]), function(t)
      list(sign = t$sign * B[[1L]]$sign, expr = call("/", t$expr, den))))
  }
  if (f %in% c("^", "**", "pow")) {
    A <- .signedTerms(a[[1L]]); n <- a[[2L]]
    if (length(A) == 1L && A[[1L]]$sign > 0) return(term(1, e))
    if (!is.numeric(n) || n != round(n) || n < 1) undecided()
    if (length(A) == 1L) return(term(if (n %% 2 == 0) 1 else A[[1L]]$sign, call("^", A[[1L]]$expr, n)))
    out <- A
    for (k in seq_len(n - 1L)) out <- .signedTerms(call("*", .termsCall(out), a[[1L]]))
    return(out)
  }
  if (f %in% c("exp", "cosh", "sqrt", "abs")) return(term(1, e))
  nonneg <- function(v) isTRUE(tryCatch(all(vapply(.signedTerms(v), `[[`, 0, "sign") > 0),
                                         error = function(err) FALSE))
  # a branch A - B under the condition A > B (or B < A) is nonnegative
  guarded <- function(v, cond) {
    if (!is.call(v) || !identical(v[[1L]], as.name("-")) || length(v) != 3L || !is.call(cond)) return(FALSE)
    op <- as.character(cond[[1L]])
    if (op %in% c(">", ">=")) return(identical(cond[[2L]], v[[2L]]) && identical(cond[[3L]], v[[3L]]))
    if (op %in% c("<", "<=")) return(identical(cond[[3L]], v[[2L]]) && identical(cond[[2L]], v[[3L]]))
    FALSE
  }
  if (f %in% c("max", "pmax") && any(vapply(a, nonneg, TRUE))) return(term(1, e))
  if (f %in% c("min", "pmin") && all(vapply(a, nonneg, TRUE))) return(term(1, e))
  if (f %in% c("piecewise", "ifelse")) {
    idx  <- if (f == "piecewise") seq(1L, length(a), by = 2L) else 2:3
    cond <- function(i) if (f == "piecewise" && i < length(a)) a[[i + 1L]]
                        else if (f == "ifelse" && i == 2L) a[[1L]] else NULL
    ok <- vapply(idx, function(i) nonneg(a[[i]]) || guarded(a[[i]], cond(i)), TRUE)
    if (all(ok)) return(term(1, e))
  }
  undecided()
}

# Internal: the signed sum of `.signedTerms()` output as one call.
.termsCall <- function(ts) {
  if (!length(ts)) return(0)
  out <- NULL
  for (t in ts) {
    out <- if (is.null(out)) { if (t$sign > 0) t$expr else call("-", t$expr) }
           else call(if (t$sign > 0) "+" else "-", out, t$expr)
  }
  out
}

# Internal: a rate as the forward rate and the rate of the backward reaction. A negative term
# belongs to the backward reaction if it vanishes when one of `products` is 0; every other term,
# such as a switch k*(1 - b), stays forward. The rate unchanged with backward "0" otherwise.
.reactionParts <- function(rate, products) {
  unchanged <- c(forward = rate, backward = "0")
  if (!length(products)) return(unchanged)
  ts <- tryCatch(.signedTerms(str2lang(rate)), error = function(e) NULL)
  if (is.null(ts)) return(unchanged)
  vanishes <- function(x) {
    vars <- all.vars(x)
    vals <- setNames(as.list(rep(1, length(vars))), vars)
    for (s in intersect(vars, products)) {
      v <- tryCatch(eval(x, modifyList(vals, setNames(list(0), s)), baseenv()), error = function(e) NA)
      if (isTRUE(v == 0)) return(TRUE)
    }
    FALSE
  }
  back <- vapply(ts, function(t) t$sign < 0 && vanishes(t$expr), TRUE)
  if (!any(back)) return(unchanged)
  text <- function(sel) if (!length(sel)) "0" else
    paste(deparse(.termsCall(sel), width.cutoff = 500L), collapse = "")
  c(forward = text(ts[!back]), backward = text(lapply(ts[back], function(t) { t$sign <- 1; t })))
}

# Internal: reactions whose rate has a backward part as two reactions, the second with the
# reversed stoichiometry. `S` has a row per reaction; `split` indexes the split rows of `S`.
.splitBackward <- function(S, rates) {
  parts <- lapply(seq_along(rates), function(k) {
    row <- S[k, ]
    .reactionParts(rates[[k]], colnames(S)[!is.na(row) & row > 0])
  })
  split <- which(vapply(parts, function(x) x[["backward"]] != "0", TRUE))
  if (!length(split)) return(list(S = S, rates = rates, split = split))
  rates[split] <- vapply(parts[split], `[[`, "", "forward")
  list(S = rbind(S, -S[split, , drop = FALSE]),
       rates = c(rates, vapply(parts[split], `[[`, "", "backward")), split = split)
}
