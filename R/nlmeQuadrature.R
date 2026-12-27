# Adaptive sparse-grid quadrature of the marginal likelihood of every group around the
# conditional mode of the normal random effects of the group, on nested Genz-Keister grids, and the ECM fits
# on it: one trust over every parameter on frozen nodes, the nodes rebuilt between the steps.


# Smolyak grids depend on the dimension and level only.
.sparseGridCache <- new.env(parent = emptyenv())

## The Smolyak grid of nested Genz-Keister rules; `key` identifies a node across levels.
.sparseGrid <- function(K, level) {
  key <- paste0(K, "_", level)
  if (is.null(.sparseGridCache[[key]])) {
    raw <- sparseGridGK(as.integer(K), as.integer(level))
    .sparseGridCache[[key]] <- list(z = raw$nodes, logAbsW = log(abs(raw$weights)),
                                    signs = sign(raw$weights), z2 = rowSums(raw$nodes^2),
                                    key = apply(round(raw$nodes * 1e12), 1, paste, collapse = " "))
  }
  .sparseGridCache[[key]]
}

## The node count of a level after pruning.
.levelNodes <- function(K, level, pruneTol = Inf) {
  w <- .sparseGrid(K, level)$logAbsW
  sum(w >= max(w) - pruneTol)
}

## Nodes eta = mode + sqrt(2) R^-1 z and log weights w exp(z'z) 2^(K/2) / |R| around the mode
## with posterior precision P = R'R, exact for a Gaussian posterior; nodes whose |w| lies
## `pruneTol` in log below the largest are dropped.
.quadratureNodes <- function(mode, precision, level, pruneTol = Inf) {
  K <- length(mode)
  grid <- .sparseGrid(K, level)
  R <- chol(precision)
  eta <- t(sqrt(2) * backsolve(R, t(grid$z))) + matrix(mode, nrow(grid$z), K, byrow = TRUE)
  colnames(eta) <- names(mode)
  logW <- (K / 2) * log(2) - sum(log(diag(R))) + grid$logAbsW + grid$z2
  keep <- grid$logAbsW >= max(grid$logAbsW) - pruneTol
  list(eta = eta[keep, , drop = FALSE], logW = logW[keep], signs = grid$signs[keep], key = grid$key[keep])
}


## Dimension-adaptive sparse grids (src/adaptiveGrid.cpp) of several integrals in lock step, each from the Smolyak
## set of `level` and the index set `starts` until the error of -2 log I is within `tol`; `logf(which, z)` gives the
## log integrands of all integrals of a round in one call. Per integral grid, index set, level, error and cap.
.adaptiveGrids <- function(K, level, starts, logf, tol, maxNodes = Inf, maxLevel = Inf) {
  n <- length(K)
  tol <- rep_len(tol, n)
  level <- rep_len(level, n)
  maxLevel <- rep_len(maxLevel, n)
  grids <- lapply(seq_len(n), function(i)
    adaptiveGridNew(K[i], level[i], if (is.null(starts[[i]])) matrix(0L, 0, K[i]) else starts[[i]],
                    as.integer(min(maxLevel[i], .Machine$integer.max))))
  capped <- logical(n)
  errorAt <- rep(NA_real_, n)
  open <- seq_len(n)
  while (length(open)) {
    pend <- lapply(grids[open], adaptiveGridPending)
    some <- which(vapply(pend, nrow, 0L) > 0L)
    vals <- vector("list", length(open))
    if (length(some)) vals[some] <- logf(open[some], pend[some])
    # every open grid absorbs, so that waiting terms whose nodes are all known are computed as well
    for (j in seq_along(open)) adaptiveGridAbsorb(grids[[open[j]]], pend[[j]], vals[[j]] %||% numeric(0))
    done <- logical(length(open))
    for (j in seq_along(open)) {
      i <- open[j]
      st <- adaptiveGridStatus(grids[[i]])
      error <- .gridError(st)
      if (error <= tol[i]) { done[j] <- TRUE; next }
      step <- adaptiveGridRefine(grids[[i]], maxNodes)
      if (step == 1L) next
      done[j] <- TRUE
      capped[i] <- TRUE
      # at the node budget the evaluated frontier joins the grid, the change by the frontier stays the error
      if (step == 2L) {
        adaptiveGridAccept(grids[[i]])
        errorAt[i] <- error
      }
    }
    open <- open[!done]
  }
  lapply(seq_len(n), function(i) {
    st <- adaptiveGridStatus(grids[[i]])
    ix <- adaptiveGridIndices(grids[[i]])
    # the old indices, the grid of the integral, start a later grid; the active ones only estimate the error
    old <- ix[attr(ix, "old"), , drop = FALSE]
    c(adaptiveGridNodes(grids[[i]]), list(indices = old, level = st$level,
      error = if (!is.na(errorAt[i])) errorAt[i] else .gridError(st),
      nodes = st$nodes, capped = capped[i]))
  })
}

## The error of -2 log I of a grid status: twice the change of log I by the active terms, their absolute
## values summed so that terms of opposite sign do not cancel, or without active terms the change from
## the grid below; Inf where the integral or the change leaves it without a sign.
.gridError <- function(st) {
  # without an active term, as at maxLevel, the change from the grid without the outermost terms
  if (!st$active) {
    if (!(st$total > 0) || !(st$total - st$shell > 0)) return(Inf)
    return(2 * abs(log(st$total / (st$total - st$shell))))
  }
  if (!(st$total > 0) || !(st$total + st$change > 0)) return(Inf)
  2 * max(abs(log1p(st$change / st$total)), log1p(st$absChange / st$total))
}

## The nodes of an adaptive grid `gr` around `mode` with posterior precision P = R'R, as
## .quadratureNodes() gives them: eta = mode + sqrt(2) R^-1 z and log weights
## log|w| + z'z + (K/2) log 2 - log|R|, with the log integrand of the grid at them; nodes whose |w|
## lies `pruneTol` in log below the largest dropped.
.gridNodes <- function(gr, mode, precision, pruneTol = Inf) {
  K <- length(mode)
  R <- chol(precision)
  z <- gr$z
  eta <- t(sqrt(2) * backsolve(R, t(z))) + matrix(mode, nrow(z), K, byrow = TRUE)
  colnames(eta) <- names(mode)
  la <- log(abs(gr$weights))
  keep <- la >= max(la) - pruneTol
  list(eta = eta[keep, , drop = FALSE], z = z[keep, , drop = FALSE],
       logW = ((K / 2) * log(2) - sum(log(diag(R))) + la + rowSums(z^2))[keep],
       signs = sign(gr$weights)[keep], key = gr$key[keep], logValues = gr$logValues[keep])
}

## The reference of the next grid from the posterior moments on `nd` (.gridNodes()) around `center`
## with precision P = R'R: NULL where the moments do not give a positive definite covariance or
## agree with the reference, center and shift below `shift` in the metric of P and the
## covariance within a factor exp(`spread`) of P^-1 in every direction. With `pattern` the reference keeps the
## zeros of the factor of the precision, on which nodes share the solves of a condition (.nodeData()).
.momentReference <- function(nd, center, precision, stems, shift = 0.1, spread = 0.2, pattern = NULL) {
  s <- .nodeSum(nd$logW + nd$logValues, nd$signs, nd$eta, stems)
  if (is.null(s)) return(NULL)
  S <- s$moment - tcrossprod(s$mean)
  Rs <- tryCatch(chol(S), error = function(e) NULL)
  if (is.null(Rs)) return(NULL)
  if (is.null(pattern)) P <- chol2inv(Rs)
  else {
    P <- crossprod(.patternFactor(S, pattern))
    Rs <- chol(chol2inv(chol(P)))
  }
  R <- chol(precision)
  d <- sqrt(sum((R %*% (s$mean - center))^2))
  ev <- eigen(tcrossprod(R %*% t(Rs)), symmetric = TRUE, only.values = TRUE)$values
  if (d < shift && max(abs(log(ev))) < spread) return(NULL)
  list(center = setNames(s$mean, names(center)), precision = `dimnames<-`(P, dimnames(precision)))
}

## The upper triangular R of the pattern `pattern` whose Gaussian with precision R'R has the covariances of S
## within the pattern: every coordinate regressed on the later ones it is coupled to.
.patternFactor <- function(S, pattern) {
  K <- nrow(S)
  R <- matrix(0, K, K)
  for (i in seq_len(K)) {
    j <- which(pattern[i, ] & seq_len(K) > i)
    b <- if (length(j)) solve(S[j, j, drop = FALSE], S[j, i]) else numeric(0)
    R[i, i] <- 1 / sqrt(S[i, i] - sum(S[i, j] * b))
    R[i, j] <- -b * R[i, i]
  }
  R
}


## Conditional modes and inner Hessians H_g (of the -2 log density, so the posterior precision
## is H_g / 2) of every group at `psi`, by the inner search of the group kernel.
.innerModes <- function(design, psi, etaInit, fixed, meta, control = list()) {
  if (!is.null(design$units)) return(.unitModes(design, psi, etaInit, fixed, control))
  lay <- design$normal
  E <- design$etaNames[, lay$stems, drop = FALSE]
  full <- setNames(numeric(length(meta$pars_full_names)), meta$pars_full_names)
  full[meta$outer_names] <- psi[meta$outer_names]
  full[as.vector(E)] <- as.vector(etaInit)
  L <- .choleskyFactor(lay, psi)
  ic <- modifyList(list(rinit = 1, rmax = 10, iterlim = 1000L, steptol = 1e-8, mtol = 1e-12,
                        eigenFloorRelative = 1e-10), control)
  fr <- nlme_group_kernel(model_cb = design$prdfn, err_cb = .errorModel(design), pars_full = full,
                          eta_warmstart = etaInit, subject_meta = meta,
                          Omega_inv_mat = chol2inv(t(L)), Omega_log_det = 2 * sum(log(diag(L))),
                          fixed = fixed, control = ic, predict_cb = .guardPredictor(.batchPredictor(design)))
  modes <- fr$eta_modes
  dimnames(modes) <- dimnames(etaInit)
  list(modes = modes, H = setNames(fr$H_GN, design$groups))
}


## Per group the matrix D_g that maps a change of the mu-referenced fixed effects to the shift
## of the group etas, eta = phi - D_g beta with phi held, one column per referenced parameter.
.referenceShift <- function(design) {
  # the conditions without a group are evaluated at psi, so referencing reads the grouped ones
  grouped <- design
  grouped$data <- design$data[unlist(design$conditions, use.names = FALSE)]
  ref <- lapply(.designParts(design), function(sd) .muReference(grouped, sd))
  pars <- unlist(lapply(ref, function(r) lapply(unname(r), `[[`, "pars")))
  stems <- lapply(.unitCoords(design), function(co) design$normal$stems[co])
  D <- setNames(Map(function(pieces, st) {
    m <- matrix(0, length(st), length(pars), dimnames = list(st, pars))
    for (p in pieces) {
      own <- .designParts(design)[[p$part]]$normal$stems
      for (e in ref[[p$part]]) m[p$at[match(e$stem, own)], e$pars] <- e$X[p$group, ]
    }
    m
  }, .unitPieces(design), stems), design$groups)
  list(pars = pars, D = D)
}


## -2 log p(y_g | eta) at the nodes of several groups in one batch: `etas` holds per group the
## node etas, `base` every other parameter. Per group the values and, with `grad`, gradient and
## Hessian (exact with `deriv2`) in `active`, parameters of `base` the prediction depends on. For the units of
## nested groupings a condition is solved once per distinct value of the columns of `zs`, the nodes before the
## back substitution, that the random effects of the condition depend on. `mode` is `control$derivMode`.
.nodeData <- function(design, groups, etas, base, active, grad, deriv2, cores, zs = NULL, mode = NULL) {
  E <- design$etaNames[, design$normal$stems, drop = FALSE]
  grad <- grad && length(active) > 0L
  # the parameters of a request are those of `base` that are no random effect and the etas of the condition
  base <- base[.setdiff(names(base), E)]
  rest <- .setdiff(names(base), active)
  jobs <- unlist(lapply(seq_along(groups), function(i) {
    u <- design$units[[match(groups[i], design$groups)]]
    nm <- if (is.null(u)) unname(E[groups[i], ]) else unname(E[groups[i], u$coords])
    lapply(design$conditions[[groups[i]]], function(cn) {
      own <- if (is.null(u)) seq_along(nm) else u$own[[cn]]
      ur <- if (!is.null(u) && !is.null(zs)) unique_rows(zs[[i]], u$need[[cn]])
      at <- ur$first %||% seq_len(nrow(etas[[i]]))
      list(group = i, cond = cn, names = nm[own], eta = unname(etas[[i]][at, own, drop = FALSE]), index = ur$index)
    })
  }), recursive = FALSE)
  n <- vapply(jobs, function(j) nrow(j$eta), 0L)
  reqCond <- rep(vapply(jobs, `[[`, "", "cond"), n)
  full <- unlist(lapply(jobs, function(j) {
    p <- c(base, setNames(numeric(length(j$names)), j$names))
    at <- length(base) + seq_along(j$names)
    lapply(seq_len(nrow(j$eta)), function(b) { p[at] <- j$eta[b, ]; p })
  }), recursive = FALSE)
  rest <- rep(lapply(jobs, function(j) c(rest, j$names)), n)
  kr <- .nodeChain(design, reqCond, full, active, rest, grad, deriv2, cores, mode) %||%
    .nodeR(design, reqCond, full, active, rest, grad, deriv2, cores)
  Q <- length(active)
  out <- lapply(etas, function(e) {
    B <- nrow(e)
    list(value = numeric(B), gradient = if (grad) matrix(0, B, Q, dimnames = list(NULL, active)),
         hessian = if (grad) array(0, c(B, Q, Q), dimnames = list(NULL, active, active)))
  })
  end <- cumsum(n)
  for (k in seq_along(jobs)) {
    i <- jobs[[k]]$group
    loc <- kr$local[seq.int(end[k] - n[k] + 1L, length.out = n[k])]
    at <- jobs[[k]]$index %||% seq_len(n[k])
    out[[i]]$value <- out[[i]]$value + vapply(loc, function(l) as.numeric(l$value), 0)[at]
    if (!grad) next
    nm <- .intersect(active, names(loc[[1L]]$gradient))
    q <- length(nm)
    if (!q) next
    m <- match(nm, active)
    pick <- match(nm, names(loc[[1L]]$gradient))
    G <- matrix(vapply(loc, function(l) l$gradient[pick], numeric(q)), q)
    H <- matrix(vapply(loc, function(l) as.numeric(l$hessian[pick, pick]), numeric(q * q)), q * q)
    out[[i]]$gradient[, m] <- out[[i]]$gradient[, m] + t(G)[at, ]
    out[[i]]$hessian[, m, m] <- out[[i]]$hessian[, m, m] + as.vector(t(H)[at, ])
  }
  out
}

## The data term of every request of .nodeData() in C++: list(local), NULL where the chain does not
## cover the model.
.nodeChain <- function(design, reqCond, full, active, rest, grad, deriv2, cores, mode = NULL) {
  pars <- if (grad) lapply(full, `[`, active) else full
  held <- if (grad) .restOf(full, rest)
  local <- function() .chainLocal(design$chain, reqCond, pars, held, grad, grad && deriv2, cores, design$bloq,
                                  design$df, perRequest = is.list(rest), narrow = grad)
  sweep <- function() .nodeSweep(design, reqCond, pars, held, active, cores)
  reverse <- grad && deriv2 && identical(.nodeMode(design, reqCond, active, held, mode), "forward-reverse")
  loc <- if (reverse) sweep() %||% local() else local() %||% if (grad && deriv2) sweep()
  if (!is.null(loc)) list(local = loc)
}

## The mode of the second derivatives in `active`: `mode`, or without one forward over reverse from four directions
## on that reach the states. Forward over forward solves along these directions alone, by values alone without any.
.nodeMode <- function(design, reqCond, active, held, mode = NULL) {
  if (is.null(design$chain) || !.evalCpp()) return("forward-forward")
  one <- !duplicated(reqCond)
  plan <- .chainLookup(design$chain, reqCond[one], rep(list(active), sum(one)), lapply(held[one], names), NULL, TRUE,
                       FALSE, narrow = TRUE)
  if (is.null(plan)) return("forward-reverse")
  n <- vapply(plan$cond, function(e) if (is.null(e$x_dirs)) e$nd else length(e$x_dirs), 0L)
  if (!max(n)) return("forward-forward")
  mode %||% if (max(n) >= 4L) "forward-reverse" else "forward-forward"
}

## The data terms of the requests `pars`, `held` on the conditions `reqCond` with gradient and exact Hessian in
## `active`, forward over reverse: a forward solve along every direction and a backward one seeded with the gradient
## of the row loss and the derivatives of that gradient along them. NULL where the chain has no sweeps or fails.
.nodeSweep <- function(design, reqCond, pars, held, active, cores) {
  K <- length(active)
  if (is.null(design$chain) || !.evalCpp() || !K) return(NULL)
  conds <- unique(reqCond)
  grid <- lapply(conds, function(cn) .emGrid(design, cn))[match(reqCond, conds)]
  plan <- .chainLookup(design$chain, reqCond, lapply(pars, names), lapply(held, names), active, TRUE, FALSE, grid,
                       tangents = K, seeds = 1L)
  if (is.null(plan)) return(NULL)
  cores <- as.integer(max(1L, cores))
  V <- diag(K)
  values <- Map(function(p, f) c(unname(p), unname(f)), pars, held)
  pre <- .chainParams(plan, values, TRUE, FALSE, cores, V)
  raw <- if (!is.null(pre)) .chainSolveRun(plan, pre$args, cores)
  r <- if (!is.null(raw)) chain_rows(plan, pre, raw, cores)
  if (is.null(r)) return(NULL)
  lr <- .rowLossDerivs(r$p, r$s, r$y, r$cens, design$df)
  l_ <- function(i, j) lr[, i + 1L, j + 1L]
  back <- chain_back(plan, pre, raw, cbind(l_(1, 0), l_(2, 0) * r$pd + l_(1, 1) * r$sd),
                     cbind(l_(0, 1), l_(1, 1) * r$pd + l_(0, 2) * r$sd), 1L, cores, FALSE)
  rraw <- if (!is.null(back)) .chainSolveRun(plan, back$args, cores, back = TRUE)
  pull <- if (!is.null(rraw)) chain_pull(plan, values, V, pre$roots, back, rraw, 1L, cores, FALSE)
  if (is.null(pull)) return(NULL)
  rows <- split(seq_along(r$p), factor(rep(seq_along(reqCond), r$n), seq_along(reqCond)))
  value <- vapply(rows, function(i) .rowLoss(r$p[i], r$s[i], r$y[i], r$cens[i], design$df), 0)
  Map(function(u, v) {
    g <- setNames(numeric(K), active)
    H <- matrix(0, K, K, dimnames = list(active, active))
    g[u$rows + 1L] <- u$ct[, 1L]
    H[u$rows + 1L, ] <- u$ct[, -1L]
    list(value = v, gradient = g, hessian = (H + t(H)) / 2)
  }, pull, value)
}

## The entries `rest` of every parameter vector, the same names for all or a list per vector.
.restOf <- function(full, rest)
  if (is.list(rest)) Map(function(p, r) p[r], full, rest) else lapply(full, `[`, rest)

## The data term of every request of .nodeData() through the R evaluation: list(local).
.nodeR <- function(design, reqCond, full, active, rest, grad, deriv2, cores) {
  preds <- .predictMany(design$prdfn, times = lapply(reqCond, function(cn) .emGrid(design, cn)),
                        parsList = if (grad) lapply(full, `[`, active) else full,
                        conditions = reqCond, fixed = if (grad) .restOf(full, rest),
                        deriv = grad, deriv2 = grad && deriv2, cores = cores)
  preds <- unname(as.list(preds))
  errs <- NULL
  if (!is.null(design$errfn)) {
    node <- .fnNode(design$errfn)
    inner <- lapply(preds, attr, "parameters")
    errs <- if (!is.null(node))
      .evalNode(node, .bundle(conds = reqCond, out = preds, pars = inner, fixed = vector("list", length(preds))),
                grad, grad && deriv2, NULL, cores)
    else lapply(seq_along(preds), function(r)
      design$errfn(out = preds[[r]], pars = inner[[r]], deriv = grad, deriv2 = grad && deriv2,
                   conditions = reqCond[r])[[1L]])
    errs <- unname(as.list(errs))
  }
  # the row map of a request depends on the request condition only
  first <- match(unique(reqCond), reqCond)
  meta <- lapply(first, function(r)
    .build_normL2_meta(setNames(list(design$data[[reqCond[r]]]), "c"), list(c = preds[[r]]),
                       if (!is.null(errs)) list(errs[[r]]), "c")[[1]])
  names(meta) <- unique(reqCond)
  pn <- if (grad) unique(unlist(lapply(c(preds, errs), function(f) dimnames(attr(f, "deriv"))[[3]])))
  normL2_kernel(preds, errs, unname(meta[reqCond]), as.character(pn), isTRUE(grad && deriv2), 1L,
                design$bloq, build_hessian = grad, local_blocks = TRUE, t_df = design$df)
}


## log N(eta_b | 0, Omega) of the node etas with, given `grad`, the gradient and Hessian in the
## referenced fixed effects `refPars` (eta_b = phi_b - D beta) and the Cholesky parameters `ch`, `cd` the
## .choleskyDerivatives() at L.
.nodePrior <- function(lay, L, eta, D, refPars, ch, grad, cd = if (grad && length(ch)) .choleskyDerivatives(lay, L)) {
  K <- lay$K
  Z <- forwardsolve(L, t(eta))
  value <- -K / 2 * log(2 * pi) - sum(log(diag(L))) - colSums(Z^2) / 2
  if (!grad) return(list(value = value))
  B <- nrow(eta)
  act <- c(refPars, ch)
  gr <- matrix(0, B, length(act), dimnames = list(NULL, act))
  he <- array(0, c(B, length(act), length(act)), dimnames = list(NULL, act, act))
  Oinv <- chol2inv(t(L))
  Dr <- D[, refPars, drop = FALSE]
  if (length(refPars)) {
    gr[, refPars] <- (eta %*% Oinv) %*% Dr
    he[, refPars, refPars] <- rep(-crossprod(Dr, Oinv %*% Dr), each = B)
  }
  if (length(ch)) {
    ia <- match(ch, lay$cholPars)
    for (a in seq_along(ch)) {
      dO <- cd$dOinv[[ia[a]]]
      gr[, ch[a]] <- -(rowSums((eta %*% dO) * eta) + if (lay$isDiag[[ch[a]]]) 2 else 0) / 2
      if (length(refPars)) he[, refPars, ch[a]] <- he[, ch[a], refPars] <- (eta %*% dO) %*% Dr
      for (k in seq_len(a))
        he[, ch[a], ch[k]] <- he[, ch[k], ch[a]] <-
          -rowSums((eta %*% cd$d2Oinv[ia[a], ia[k], , ]) * eta) / 2
    }
  }
  list(value = value, gradient = gr, hessian = he)
}


## The factors of Omega of every grouping at `psi`, with `ch` the .choleskyDerivatives() where the grouping has
## one of these parameters.
.priorParts <- function(design, psi, ch = character(0)) lapply(.designParts(design), function(sd) {
  L <- .choleskyFactor(sd$normal, psi)
  own <- .intersect(ch, sd$normal$cholPars)
  list(lay = sd$normal, L = L, ch = own, cd = if (length(own)) .choleskyDerivatives(sd$normal, L))
})

## .nodePrior() of a unit, the sum over the groups `pieces` of the unit.
.unitPrior <- function(parts, pieces, eta, D, refPars, ch, grad) {
  one <- function(p, x, d, ch) .nodePrior(p$lay, p$L, x, d, refPars, ch, grad, p$cd)
  if (length(pieces) == 1L) return(one(parts[[1L]], eta, D, ch))
  act <- c(refPars, ch)
  B <- nrow(eta)
  out <- list(value = numeric(B))
  if (grad) out[c("gradient", "hessian")] <-
    list(matrix(0, B, length(act), dimnames = list(NULL, act)),
         array(0, c(B, length(act), length(act)), dimnames = list(NULL, act, act)))
  for (pc in pieces) {
    p <- parts[[pc$part]]
    a <- one(p, eta[, pc$at, drop = FALSE], if (!is.null(D)) D[pc$at, , drop = FALSE], p$ch)
    out$value <- out$value + a$value
    if (!grad) next
    m <- match(c(refPars, p$ch), act)
    out$gradient[, m] <- out$gradient[, m] + a$gradient
    out$hessian[, m, m] <- out$hessian[, m, m] + a$hessian
  }
  out
}


## Signed log-sum-exp of the log integrand over the nodes: log L, the weights, the posterior
## moments of the etas and, with per-node gradients and Hessians of the log integrand, those of
## -2 log L (the weighted node Hessians plus the weighted covariance of the node gradients).
.nodeSum <- function(logInt, signs, eta, stems, gr = NULL, he = NULL) {
  M <- max(logInt)
  s <- sum(signs * exp(logInt - M))
  if (!is.finite(s) || s <= 0) return(NULL)
  logL <- M + log(s)
  w <- signs * exp(logInt - logL)
  out <- list(logL = logL, mean = setNames(drop(w %*% eta), stems),
              moment = `dimnames<-`(crossprod(eta, w * eta), list(stems, stems)),
              maxWeight = max(abs(w)), nEff = 1 / sum(w^2))
  if (is.null(gr)) return(out)
  g1 <- drop(w %*% gr)
  Q <- ncol(gr)
  H <- matrix(colSums(w * matrix(he, length(w))), Q, Q) + crossprod(gr, w * gr) - tcrossprod(g1)
  out$gradient <- setNames(-2 * g1, colnames(gr))
  out$hessian <- `dimnames<-`(-2 * H, list(colnames(gr), colnames(gr)))
  out
}


## The quadrature objective: `rebuild(psi, level, tol)` places the nodes around the modes at
## `psi`, each group at the group level (see `rebuild`); `value(pars)` is -2 log L on the frozen nodes,
## frozen in phi = X beta + eta for the mu-referenced fixed effects, in eta for the other etas.
.quadratureObjective <- function(design, start, fixed, control = list()) {
  lay <- design$normal
  E <- design$etaNames[, lay$stems, drop = FALSE]
  meta <- .foceiMeta(design, start, fixed)
  .requireM3(design, meta, "Quadrature")
  cores <- getOption("dMod2.cores", 1L)
  coords <- .unitCoords(design)
  dims <- lengths(coords)
  pieces <- .unitPieces(design)
  stems <- lapply(coords, function(co) lay$stems[co])
  center <- function(m) lapply(seq_along(coords), function(i) setNames(m[i, coords[[i]]], stems[[i]]))
  maxLevel <- control$maxLevel %||% (dims + 8L)
  maxNodes <- control$maxNodes %||% 1000L
  pruneTol <- control$pruneTol %||% Inf
  maxRecenter <- control$maxRecenter %||% 5L
  shift <- .referenceShift(design)
  state <- new.env()
  state$modes <- matrix(0, nrow(E), lay$K, dimnames = dimnames(E))
  state$stamp <- 0L

  # log integrand of `groups` at their node etas at the rebuild point, forward only
  integrand <- function(groups, etas, psi, zs = NULL) {
    parts <- .priorParts(design, psi)
    data <- .nodeData(design, groups, etas, psi, character(0), FALSE, FALSE, cores, zs)
    Map(function(d, eta, pc) -d$value / 2 + .unitPrior(parts, pc, eta, NULL, character(0), character(0), FALSE)$value,
        data, etas, pieces[match(groups, design$groups)])
  }

  # a level within the node budget; it is evaluated, and the tolerance raises a group to it up to
  # maxLevel
  allowed <- function(l, K = lay$K) !is.na(l) && .levelNodes(K, l, pruneTol) <= maxNodes
  # per group the highest level within the budget up to `level`, at least the dimension
  accepted <- function(level) vapply(seq_along(dims), function(i) {
    l <- as.integer(rep_len(level, length(dims))[i])
    while (l > dims[i] && !allowed(l, dims[i])) l <- l - 1L
    max(l, if (is.null(design$units)) l else dims[i])
  }, 0L)

  # each group on a dimension-adaptive grid (.adaptiveGrids()) from the Smolyak set of `level` and the index set
  # of the last rebuild, refined until the error of the group -2 log L is within tol / G. The grid starts at the
  # mode with the Laplace precision and, with `recenter`, moves to the posterior mean and covariance on the grid
  # until they agree with the reference (.momentReference()), in at most `maxRecenter` further grids.
  rebuild <- function(psi, level, tol = Inf, etaInit = state$modes, recenter = TRUE) {
    psi <- c(psi, fixed[.setdiff(names(fixed), names(psi))])
    im <- .innerModes(design, psi, etaInit, fixed, meta, control$innerControl %||% list())
    state$modes <- im$modes
    state$H <- im$H
    state$psi0 <- psi
    state$stamp <- state$stamp + 1L
    state$memo <- NULL
    G <- length(design$groups)
    centers <- center(im$modes)
    from <- accepted(level)
    precisions <- lapply(im$H, `/`, 2)
    starts <- state$indices %||% vector("list", G)
    grids <- vector("list", G)
    open <- seq_len(G)
    for (round in 0:(if (recenter) maxRecenter else 0L)) {
      Rs <- lapply(open, function(i) chol(precisions[[i]]))
      etaOf <- function(j, z) {
        eta <- t(sqrt(2) * backsolve(Rs[[j]], t(z))) + matrix(centers[[open[j]]], nrow(z), ncol(z), byrow = TRUE)
        `colnames<-`(eta, stems[[open[j]]])
      }
      logf <- function(which, z) integrand(design$groups[open[which]], Map(etaOf, which, z), psi, z)
      grids[open] <- .adaptiveGrids(dims[open], from[open], starts[open], logf, tol / G,
                                    maxNodes, rep_len(maxLevel, G)[open])
      nds <- lapply(open, function(i) .gridNodes(grids[[i]], centers[[i]], precisions[[i]], pruneTol))
      logZ <- vapply(nds, function(nd)
        .nodeSum(nd$logW + nd$logValues, nd$signs, nd$eta, colnames(nd$eta))$logL %||% NA_real_, 0)
      # a moved grid without a positive sum, or with a level error above the tolerance and above the
      # error before the move, gives way to the grid before the move, whose level error is then at
      # least the difference of -2 log Z between the two
      if (round > 0L) {
        lost <- vapply(seq_along(open), function(j)
          is.na(logZ[j]) || grids[[open[j]]]$error > max(previous[[j]]$grid$error, tol / G), TRUE)
        for (j in which(lost)) {
          i <- open[j]
          grids[[i]] <- previous[[j]]$grid
          if (!is.na(logZ[j]))
            grids[[i]]$error <- max(grids[[i]]$error, 2 * abs(logZ[j] - previous[[j]]$logZ))
          centers[[i]] <- previous[[j]]$center
          precisions[[i]] <- previous[[j]]$precision
        }
        open <- open[!lost]
        nds <- nds[!lost]
        logZ <- logZ[!lost]
        if (!length(open)) break
      }
      if (!recenter || round == maxRecenter) break
      refs <- lapply(seq_along(open), function(j)
        .momentReference(nds[[j]], centers[[open[j]]], precisions[[open[j]]], stems[[open[j]]],
                         pattern = design$units[[open[j]]]$pattern))
      moved <- !vapply(refs, is.null, TRUE)
      previous <- Map(function(i, z) list(grid = grids[[i]], center = centers[[i]], precision = precisions[[i]],
                                          logZ = z), open[moved], logZ[moved])
      for (j in which(moved)) {
        i <- open[j]
        centers[[i]] <- refs[[j]]$center
        precisions[[i]] <- refs[[j]]$precision
      }
      open <- open[moved]
      if (!length(open)) break
    }
    state$centers <- centers
    state$precisions <- precisions
    state$indices <- lapply(grids, `[[`, "indices")
    state$levels <- vapply(grids, `[[`, 0L, "level")
    state$levelError <- vapply(grids, `[[`, 0, "error")
    state$capped <- vapply(grids, `[[`, TRUE, "capped") |
      from < as.integer(rep_len(level, G))
    state$nodes <- lapply(seq_len(G), function(i) .gridNodes(grids[[i]], centers[[i]], precisions[[i]], pruneTol))
    invisible(state)
  }

  # the nodes of a rebuild, to return to without a new mode search
  fields <- c("modes", "H", "centers", "precisions", "psi0", "levels", "levelError", "capped", "nodes", "indices")
  snapshot <- function() mget(fields, envir = state)
  restore <- function(snap) {
    list2env(snap, envir = state)
    state$stamp <- state$stamp + 1L
    state$memo <- NULL
    invisible(state)
  }

  # the data term at the frozen nodes, recomputed only when a parameter it depends on changes or
  # more derivatives are asked for
  dataTerm <- function(base, dataActive, grad, deriv2) {
    key <- list(state$stamp, base[dataActive])
    m <- state$memo
    if (!is.null(m) && identical(m$key, key) && m$grad >= grad && m$deriv2 >= deriv2) return(m$value)
    out <- .nodeData(design, design$groups, lapply(state$nodes, `[[`, "eta"), base, dataActive,
                     grad, deriv2, cores, lapply(state$nodes, `[[`, "z"), control$derivMode)
    state$memo <- list(key = key, grad = grad, deriv2 = deriv2, value = out)
    out
  }

  value <- function(pars, fixed = NULL, deriv = TRUE, deriv2 = FALSE, ...) {
    psi <- state$psi0
    psi[names(pars)] <- pars
    psi[names(fixed)] <- fixed
    active <- names(pars)
    refPars <- .intersect(active, shift$pars)
    ch <- .intersect(active, lay$cholPars)
    dataActive <- .setdiff(active, c(refPars, lay$cholPars))
    parts <- .priorParts(design, psi, if (deriv) ch else character(0))
    # the prediction sees phi at the rebuild point and the current other parameters
    base <- state$psi0
    base[dataActive] <- psi[dataActive]
    data <- dataTerm(base, dataActive, deriv, deriv2)
    per <- lapply(seq_along(design$groups), function(i) {
      g <- design$groups[i]
      nodes <- state$nodes[[i]]
      dBeta <- psi[shift$pars] - state$psi0[shift$pars]
      eta <- nodes$eta - matrix(drop(shift$D[[g]] %*% dBeta), nrow(nodes$eta), dims[i], byrow = TRUE)
      pr <- .unitPrior(parts, pieces[[i]], eta, shift$D[[g]], refPars, ch, deriv)
      logInt <- nodes$logW + pr$value - data[[i]]$value / 2
      gr <- he <- NULL
      if (deriv) {
        Q <- length(active)
        gr <- matrix(0, length(logInt), Q, dimnames = list(NULL, active))
        he <- array(0, c(length(logInt), Q, Q), dimnames = list(NULL, active, active))
        pa <- c(refPars, ch)
        gr[, pa] <- pr$gradient
        he[, pa, pa] <- pr$hessian
        if (length(dataActive)) {
          gr[, dataActive] <- -data[[i]]$gradient / 2
          he[, dataActive, dataActive] <- -data[[i]]$hessian / 2
        }
      }
      out <- .nodeSum(logInt, nodes$signs, eta, stems[[i]], gr, he)
      if (is.null(out))
        stop("em: the quadrature of group ", g, " is not resolved; raise the level.", call. = FALSE)
      out
    })
    v <- -2 * sum(vapply(per, `[[`, 0, "logL"))
    gr <- if (deriv) Reduce(`+`, lapply(per, `[[`, "gradient"))
    hs <- if (deriv) Reduce(`+`, lapply(per, `[[`, "hessian"))
    # the data of conditions without a group enter as they are
    if (length(design$freeConditions)) {
      free <- design$objfn(pars = psi[.intersect(names(psi), attr(design$objfn, "parameters"))],
                           fixed = fixed, deriv = deriv, deriv2 = deriv2,
                           conditions = design$freeConditions)
      v <- v + free$value
      if (deriv) {
        nm <- .intersect(active, names(free$gradient))
        gr[nm] <- gr[nm] + free$gradient[nm]
        hs[nm, nm] <- hs[nm, nm] + free$hessian[nm, nm]
      }
    }
    out <- objlist(value = v, gradient = gr %||% setNames(numeric(length(pars)), active),
                   hessian = hs %||% matrix(0, length(pars), length(pars)))
    attr(out, "moments") <- lapply(per, `[[`, "moment")
    attr(out, "means") <- lapply(per, `[[`, "mean")
    attr(out, "diagnostics") <- data.frame(group = design$groups,
                                           maxWeight = vapply(per, `[[`, 0, "maxWeight"),
                                           nEff = vapply(per, `[[`, 0, "nEff"))
    out
  }
  class(value) <- c("objfn", "fn")
  attr(value, "parameters") <- names(start)
  list(value = value, rebuild = rebuild, integrand = integrand, state = state, allowed = allowed,
       modes = function() center(state$modes),       snapshot = snapshot, restore = restore)
}


## The predicted decrease of -2 log L of a Newton step, g' H^-1 g / 2. Where the Hessian is not
## positive definite, as where the variance of a random effect runs to 0, the directions without
## positive curvature add the linear decrease of a step of `rmax` along their gradient.
.newtonDecrement <- function(ev, rmax = 10) {
  R <- tryCatch(chol(ev$hessian), error = function(e) NULL)
  if (!is.null(R)) return(sum(backsolve(R, ev$gradient, transpose = TRUE)^2) / 2)
  e <- eigen((ev$hessian + t(ev$hessian)) / 2, symmetric = TRUE)
  g <- drop(crossprod(e$vectors, ev$gradient))
  curved <- e$values > sqrt(.Machine$double.eps) * max(abs(e$values))
  sum(g[curved]^2 / e$values[curved]) / 2 + rmax * sqrt(sum(g[!curved]^2))
}

## Whether the prediction and error model have second derivatives; the evaluation stays in the
## memo of the data term.
.hasDeriv2 <- function(q, psi, fixed)
  tryCatch({ q$value(psi, fixed = fixed, deriv2 = TRUE); TRUE }, error = function(e) FALSE)


## The final evaluation at `psi`, the value on the nodes of the fit, gradient and Hessian on finer ones, the
## Hessian exact where the chain has second derivatives, and the conditional covariance of the etas, M - m m' per group.
## The stage trace holds the levels per group as attribute "levels".
.quadratureResult <- function(design, q, psi, fixed, iterations, converged, trace,
                              exact = .hasDeriv2(q, psi, fixed), stopReason = NULL, hessian = TRUE, tol = 0.1) {
  # the Hessian on grids of a tenth of the tolerance, the value on those of the fit: the smallest eigenvalues,
  # which set the largest standard errors, need the finer grids
  finer <- if (hessian) {
    snap <- q$snapshot()
    q$rebuild(psi, .hessianLevel(design), 0.1 * tol)
    force(exact)
    h <- q$value(psi, fixed = fixed, deriv2 = exact)
    q$restore(snap)
    h
  }
  out <- q$value(psi, fixed = fixed, deriv = FALSE)
  out[c("gradient", "hessian")] <- list(finer$gradient, finer$hessian)
  cov <- Map(function(M, m) M - tcrossprod(m), attr(out, "moments"), attr(out, "means"))
  if (!is.null(trace)) attr(trace, "levels") <- .levelTable(design, q$state)
  list(argument = psi, value = out$value, gradient = out$gradient, hessian = out$hessian,
       etaModes = q$state$modes, etaCov = setNames(cov, design$groups),
       converged = converged, iterations = iterations, stopReason = stopReason, stageTrace = trace)
}

## Per group the level, node count, estimated level error and whether the level is capped.
.levelTable <- function(design, st)
  data.frame(group = design$groups, level = st$levels, nodes = vapply(st$nodes, function(n) nrow(n$eta), 0L),
             levelError = st$levelError, capped = st$capped %||% FALSE)


## ECM by quadrature from `start`: per stage the nodes rebuilt at the current parameters and one
## trust over every parameter on them, until the stop "decrement" or "resolution" of em(); the fit
## returns the best iterate.
.fitQuadrature <- function(design, start, fixed, control = list(), verbose = FALSE,
                           etaInit = NULL) {
  qc <- control$quadrature %||% list()
  # the default level, one above the dimension, per group
  levels <- if (is.null(qc$levels)) list(lengths(.unitCoords(design)) + 1L) else as.list(qc$levels)
  tol <- qc$tol %||% 0.1
  nIt <- qc$maxECMPerStage %||% 10L
  q <- .quadratureObjective(design, start, fixed, modifyList(control, qc))
  if (!is.null(etaInit)) q$state$modes <- etaInit
  psi <- start
  q$rebuild(psi, levels[[1]], tol)
  exact <- .hasDeriv2(q, psi, fixed)
  step <- .trustControl(list(rinit = 1, rmax = 10, hessianMethod = if (exact) "exact" else "gn",
                             tolControl = list(ftol = 1e-8, mtol = 1e-8)),
                        qc$cm1Control, label = "cm1Control")
  rows <- list(); best <- NULL; reason <- "iterlim"
  for (stage in seq_along(levels)) {
    level <- levels[[stage]]
    prev <- NULL; reason <- "iterlim"
    for (it in seq_len(nIt)) {
      if (it > 1L || stage > 1L) q$rebuild(psi, level, tol)
      ev <- q$value(psi, fixed = fixed, deriv2 = exact)
      dec <- .newtonDecrement(ev)
      st <- q$state
      at <- list(psi = psi, value = ev$value, levels = st$levels, snapshot = q$snapshot())
      # values on higher levels supersede those on lower ones
      if (is.null(best) || !identical(best$levels, at$levels) || at$value < best$value) best <- at
      last <- at
      rows[[length(rows) + 1L]] <- data.frame(level = max(level), ecmIter = it, OFV = ev$value, decrement = dec,
                                              resolution = sum(st$levelError[is.finite(st$levelError)]),
                                              maxLevel = max(st$levels), capped = sum(st$capped),
                                              nodes = sum(vapply(st$nodes, function(n) nrow(n$eta), 0L)),
                                              maxSoftmax = max(attr(ev, "diagnostics")$maxWeight),
                                              nEffMin = min(attr(ev, "diagnostics")$nEff))
      if (verbose) message(sprintf("em(quadrature) level %d ecm %d: -2 log L %.6f, decrement %.2e, capped groups %d",
                                   max(level), it, ev$value, dec, sum(st$capped)))
      if (dec < (qc$tolDecrement %||% 1e-4)) { reason <- "decrement"; break }
      # the frozen nodes predicted a decrease the rebuilt ones do not show. A predicted decrease
      # within the jump from frozen to rebuilt nodes and within the level error is below what these
      # levels resolve; after a larger one the step is halved on the nodes before it.
      if (!is.null(prev) && identical(prev$levels, at$levels) && at$value > prev$value) {
        if (prev$value - frozen <= min(at$value - frozen, sum(st$levelError[is.finite(st$levelError)]))) {
          reason <- "resolution"; break
        }
        if (it == nIt) break
        psi <- (psi + prev$psi) / 2
        q$restore(prev$snapshot)
        frozen <- q$value(psi, fixed = fixed, deriv = FALSE)$value
        next
      }
      prev <- at
      if (it == nIt) break
      cm <- .innerTrust(modifyList(step, list(objfun = q$value, parinit = psi, fixed = fixed,
                                              iterlim = qc$maxCm1Iter %||% 30L)))
      psi <- cm$argument
      frozen <- cm$value
    }
  }
  if (!identical(best, last)) q$restore(best$snapshot)
  fit <- .quadratureResult(design, q, best$psi, fixed, length(rows), reason != "iterlim",
                           do.call(rbind, rows), exact, reason, hessian = !isFALSE(qc$hessian), tol = tol)
  if (!isFALSE(qc$certificate))
    fit$certificate <- .quadratureCertificate(design, q, best$psi, fixed, qc$certificate %||% list(), tol)
  fit
}


## Laplace-EM: CM-1 on the frozen nodes of level K + 1 (one node would drop the posterior
## variance), Omega from the moments eta* eta*' + (H / 2)^-1, until the extrapolated distance
## to the fixed point is below `epsECM`; the reported value on adaptive grids as for the quadrature method.
.fitLaplaceEM <- function(design, start, fixed, control = list(), verbose = FALSE) {
  lay <- design$normal
  level <- lengths(.unitCoords(design)) + 1L
  qc <- control$quadrature %||% list()
  q <- .quadratureObjective(design, start, fixed, modifyList(control, qc))
  structural <- .setdiff(names(start), lay$cholPars)
  psi <- start
  q$rebuild(psi, level, recenter = FALSE)
  exact <- length(structural) > 0L && .hasDeriv2(q, psi[structural], fixed)
  cm1 <- .trustControl(list(rinit = 1, rmax = 10, hessianMethod = if (exact) "exact" else "gn",
                            tolControl = list(ftol = 1e-8, mtol = 1e-8)),
                       qc$cm1Control, label = "cm1Control")
  rows <- list(); conv <- FALSE; last <- Inf
  for (it in seq_len(qc$maxECM %||% 200L)) {
    if (it > 1L) q$rebuild(psi, level, recenter = FALSE)
    before <- psi
    # with every structural parameter fixed only Omega moves
    cm <- if (length(structural))
      .innerTrust(modifyList(cm1, list(objfun = q$value, parinit = psi[structural], fixed = fixed,
                                       iterlim = qc$maxCm1Iter %||% 30L)))
      else list(argument = psi[structural], value = q$value(psi[structural], fixed = c(fixed, psi), deriv = FALSE)$value)
    psi[structural] <- cm$argument
    q$rebuild(psi, level, recenter = FALSE)
    moments <- Map(function(H, m) tcrossprod(m) + 2 * chol2inv(chol(H)), q$state$H, q$modes())
    upd <- .updateUnits(design, moments, fixed)
    psi[.intersect(names(psi), names(upd))] <- upd[.intersect(names(psi), names(upd))]
    dpsi <- max(abs(psi - before))
    # EM contracts linearly: the remaining distance is about dpsi rate / (1 - rate)
    rate <- min(dpsi / last, 0.999)
    distance <- if (is.finite(last)) dpsi * rate / (1 - rate) else Inf
    last <- dpsi
    rows[[length(rows) + 1L]] <- data.frame(level = max(level), ecmIter = it, OFV = cm$value,
                                            deltaPsi = dpsi, distance = distance)
    if (verbose) message(sprintf("em(laplaceEM) ecm %d: -2 log L %.6f, |delta psi| %.2e", it, cm$value, dpsi))
    if (max(dpsi, distance) < (qc$epsECM %||% 1e-5)) { conv <- TRUE; break }
  }
  q$rebuild(psi, level, qc$tol %||% 0.1)
  .quadratureResult(design, q, psi, fixed, length(rows), conv, do.call(rbind, rows), exact,
                    hessian = !isFALSE(qc$hessian), tol = qc$tol %||% 0.1)
}


## Importance sampling at the estimate: per group a t5 proposal at the center and covariance of the grid, `points`
## draws on 8 randomly shifted rank-1 lattices. A group is flagged when the group quadrature is off by
## more than 3 SE plus max(tol / G, level error), or the Pareto shape exceeds 0.7.
.quadratureCertificate <- function(design, q, psi, fixed, control = list(), tol = Inf) {
  lay <- design$normal
  K <- lay$K
  st <- q$state
  shifts <- 8L
  n <- .nextPrime(ceiling((control$points %||% 256L) / shifts))
  lattice <- .latticePoints(n, K + 1L)
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv()))
  set.seed(control$seed %||% 1L)
  u <- do.call(rbind, lapply(seq_len(shifts), function(s) (lattice + matrix(stats::runif(K + 1L), n, K + 1L, byrow = TRUE)) %% 1))
  z <- stats::qnorm(u[, 1:K, drop = FALSE])
  scale <- sqrt(stats::qchisq(u[, K + 1L], 5) / 5)
  ests <- st$nodes
  # the quadrature at psi: the rebuilt nodes are those of psi after the final evaluation
  quad <- vapply(seq_along(design$groups), function(i) {
    ev <- q$integrand(design$groups[i], list(ests[[i]]$eta), c(psi, fixed), list(ests[[i]]$z))[[1]]
    s <- .nodeSum(ests[[i]]$logW + ev, ests[[i]]$signs, ests[[i]]$eta, colnames(ests[[i]]$eta))
    if (is.null(s)) NA_real_ else s$logL
  }, 0)
  draws <- lapply(seq_along(design$groups), function(i) {
    # the proposal covariance P^-1 = C C' with C^-1 = chol(P), without inverting P, which a
    # collapsed random effect makes ill-conditioned
    Cinv <- chol(st$precisions[[i]])
    K <- nrow(Cinv)
    eta <- matrix(st$centers[[i]], nrow(z), K, byrow = TRUE) + t(backsolve(Cinv, t(z[, 1:K, drop = FALSE]))) / scale
    colnames(eta) <- names(st$centers[[i]])
    d <- Cinv %*% (t(eta) - st$centers[[i]])
    logProposal <- lgamma((5 + K) / 2) - lgamma(5 / 2) - K / 2 * log(5 * pi) + sum(log(diag(Cinv))) -
      (5 + K) / 2 * log1p(colSums(d^2) / 5)
    list(eta = eta, logProposal = logProposal)
  })
  logF <- q$integrand(design$groups, lapply(draws, `[[`, "eta"), c(psi, fixed))
  levelError <- st$levelError
  rows <- lapply(seq_along(design$groups), function(i) {
    lw <- logF[[i]] - draws[[i]]$logProposal
    mx <- max(lw)
    perShift <- vapply(split(exp(lw - mx), rep(seq_len(shifts), each = n)), mean, 0)
    est <- mean(perShift)
    se <- stats::sd(perShift) / sqrt(shifts) / est
    data.frame(group = design$groups[i], level = st$levels[i], quadrature = -2 * quad[i],
               importance = -2 * (mx + log(est)), se = 2 * se, khat = .paretoShape(lw),
               levelError = levelError[i], capped = isTRUE(st$capped[i]))
  })
  out <- do.call(rbind, rows)
  allowed <- pmax(if (is.finite(tol)) tol / nrow(out) else 0, out$levelError, na.rm = TRUE)
  out$flag <- abs(out$quadrature - out$importance) > 3 * out$se + allowed | out$khat > 0.7
  out
}

## The smallest prime >= n.
.nextPrime <- function(n) {
  n <- max(2L, as.integer(n))
  repeat {
    if (n < 4L || all(n %% 2:floor(sqrt(n)) != 0L)) return(n)
    n <- n + 1L
  }
}

## A Korobov rank-1 lattice of n points in [0, 1)^s whose generator minimizes the P2 criterion.
.latticePoints <- function(n, s) {
  k <- 0:(n - 1L)
  b2 <- function(x) x^2 - x + 1 / 6
  merit <- function(a) {
    z <- (a^(0:(s - 1L))) %% n
    x <- outer(k, z) %% n / n
    mean(apply(1 + 2 * pi^2 * b2(x), 1, prod))
  }
  cand <- 2:max(2L, n - 1L)
  a <- cand[which.min(vapply(cand, merit, 0))]
  outer(k, (a^(0:(s - 1L))) %% n) %% n / n
}

## The Pareto shape estimate of the upper tail of the log weights `lw` (Zhang and Stephens,
## with the weakly informative prior of Vehtari et al.), over the largest min(S / 5, 3 sqrt(S)).
.paretoShape <- function(lw) {
  S <- length(lw)
  M <- ceiling(min(0.2 * S, 3 * sqrt(S)))
  lw <- sort(lw - max(lw))
  cut <- lw[S - M]
  x <- exp(lw[(S - M + 1):S]) - exp(cut)
  if (all(x <= 0)) return(-Inf)
  N <- length(x)
  grid <- 30 + floor(sqrt(N))
  xstar <- x[floor(N / 4 + 0.5)]
  theta <- 1 / x[N] + (1 - sqrt(grid / (seq_len(grid) - 0.5))) / 3 / xstar
  profile <- vapply(theta, function(t) { k <- mean(log1p(-t * x)); log(-t / k) - k - 1 }, 0)
  lt <- N * profile
  w <- exp(lt - max(lt)); w <- w / sum(w)
  k <- mean(log1p(-sum(theta * w) * x))
  (k * N + 5) / (N + 10)
}
