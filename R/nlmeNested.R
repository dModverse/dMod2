# Random effects over nested groupings as units of integration of their own dimension: a unit is a
# group of the coarsest grouping with the groups of the finer groupings inside it. Quadrature, SAEM
# and Laplace-EM read a design through the accessors below, so that one grouping is the case of one part.


## The design of the units of `design`, or NULL where the groupings are not nested, a component holding more
## than one group of every grouping or a condition several groups of one. The random effects of a unit are
## a row of `etaNames` with one column per random effect and slot, NA where a unit has fewer groups. The
## columns of the finer groupings come first and the coarsest last: eliminated in this order the
## posterior precision has no fill between groups that share no condition.
.nestedDesign <- function(design) {
  parts <- design$groupings
  comps <- design$components
  if (is.null(parts) || any(vapply(parts, function(sd) sd$normal$K == 0L || length(sd$blocks) !=
                                     sum(vapply(sd$blocks, function(b) b$dist == "normal", TRUE)), TRUE))) return(NULL)
  groupOf <- lapply(parts, function(sd)
    setNames(rep(names(sd$conditions), lengths(sd$conditions)), unlist(sd$conditions, use.names = FALSE)))
  if (any(vapply(groupOf, function(g) anyDuplicated(names(g)) > 0L, TRUE))) return(NULL)
  outer <- which(vapply(groupOf, function(g) all(vapply(comps, function(u) {
    gs <- unique(unname(g[u$conditions]))
    length(gs) == 1L && !is.na(gs)
  }, TRUE)), TRUE))
  if (!length(outer)) return(NULL)
  inner <- .setdiff(order(-vapply(parts, function(sd) length(sd$groups), 0L)), outer[1])
  ord <- c(inner, outer[1])
  parts <- parts[ord]
  groupOf <- groupOf[ord]
  n <- length(parts)

  inside <- lapply(comps, function(u) lapply(groupOf, function(g) {
    gs <- unique(unname(g[u$conditions]))
    gs[!is.na(gs)]
  }))
  slots <- vapply(seq_len(n), function(k) max(vapply(inside, function(x) length(x[[k]]), 0L)), 0L)
  width <- unname(vapply(parts, function(sd) sd$normal$K, 0L))
  offset <- cumsum(c(0L, slots * width))[seq_len(n)]
  cols <- function(k, slot) offset[k] + (slot - 1L) * width[k] + seq_len(width[k])
  K <- sum(slots * width)
  stems <- unlist(lapply(seq_len(n), function(k) if (slots[k] == 1L) parts[[k]]$normal$stems else
    paste0(rep(parts[[k]]$normal$stems, slots[k]), ".", rep(seq_len(slots[k]), each = width[k]))))
  groups <- vapply(inside, function(x) x[[n]], "")
  E <- matrix(NA_character_, length(groups), K, dimnames = list(groups, stems))
  where <- lapply(parts, function(sd) matrix(0L, length(sd$groups), sd$normal$K, dimnames = dimnames(sd$etaNames)))
  units <- lapply(seq_along(comps), function(i) {
    pieces <- unlist(lapply(seq_len(n), function(k) lapply(seq_along(inside[[i]][[k]]), function(s)
      list(part = k, group = inside[[i]][[k]][s], cols = cols(k, s)))), recursive = FALSE)
    coords <- unlist(lapply(pieces, `[[`, "cols"))
    pieces <- lapply(pieces, function(p) c(p, list(at = match(p$cols, coords))))
    own <- lapply(setNames(nm = comps[[i]]$conditions), function(cn)
      unlist(lapply(pieces, function(p) if (identical(unname(groupOf[[p$part]][cn]), p$group)) p$at)))
    list(coords = coords, pieces = pieces, own = own, pattern = .fillPattern(length(coords), c(own, lapply(pieces, `[[`, "at"))))
  })
  for (i in seq_along(units)) for (p in units[[i]]$pieces) {
    E[i, p$cols] <- parts[[p$part]]$etaNames[p$group, parts[[p$part]]$normal$stems]
    where[[p$part]][p$group, ] <- i + (p$cols - 1L) * length(groups)
  }
  units <- lapply(units, function(u) c(u, list(need = lapply(u$own, .solveColumns, pattern = u$pattern))))

  lays <- lapply(parts, `[[`, "normal")
  cholPars <- unlist(lapply(lays, `[[`, "cholPars"), use.names = FALSE)
  blocks <- unlist(lapply(seq_len(n), function(k) lapply(seq_len(slots[k]), function(s)
    list(loc = unname(lays[[k]]$loc) + cols(k, s)[1L] - 1L, par = lays[[k]]$cholPars))), recursive = FALSE)
  normal <- list(K = K, stems = stems, short = sub("^eta_", "", stems), cholPars = cholPars,
                 loc = do.call(rbind, lapply(blocks, `[[`, "loc")),
                 isDiag = unlist(lapply(lays, function(l) l$isDiag)),
                 at = match(unlist(lapply(blocks, `[[`, "par")), cholPars))
  names(normal$isDiag) <- cholPars
  out <- unclass(design)
  out[c("groupings", "components")] <- NULL
  structure(c(out, list(parts = parts, groups = groups,
                        conditions = setNames(lapply(comps, `[[`, "conditions"), groups), etaNames = E,
                        normal = normal, units = units, where = where)), class = "emdesign")
}

## The pattern of the Cholesky factor R, upper triangular, of a K x K matrix whose entries couple the sets `cliques`.
.fillPattern <- function(K, cliques) {
  B <- diag(K) > 0
  for (s in cliques) B[s, s] <- TRUE
  for (i in seq_len(K)) {
    j <- which(B[i, ] & seq_len(K) > i)
    B[j, j] <- TRUE
  }
  B & upper.tri(B, diag = TRUE)
}

## The columns of z that the rows `at` of R^-1 z depend on, for R of the pattern `pattern`.
.solveColumns <- function(at, pattern) {
  hit <- seq_len(nrow(pattern)) %in% at
  for (i in seq_len(nrow(pattern))) if (hit[i]) hit <- hit | pattern[i, ]
  which(hit)
}


## The designs per grouping, and per grouping the places of the group etas in the matrix of units x columns.
.designParts <- function(design) design$parts %||% list(design)

.partPlaces <- function(design) {
  if (!is.null(design$where)) return(design$where)
  E <- design$etaNames[, design$normal$stems, drop = FALSE]
  list(matrix(seq_along(E), nrow(E), dimnames = dimnames(E)))
}

## The level of the grids that give the Hessian: nested groupings take the one that is exact for the fourth moments of
## a Gaussian posterior, which the derivatives in Omega are made of.
.hessianLevel <- function(design) lengths(.unitCoords(design)) + if (is.null(design$units)) 1L else 2L

## Per unit the columns the unit has random effects in, and the groups they belong to: `part`, `group` and the
## positions `at` among the columns of the unit.
.unitCoords <- function(design) {
  if (!is.null(design$units)) return(lapply(design$units, `[[`, "coords"))
  rep(list(seq_len(design$normal$K)), length(design$groups))
}

.unitPieces <- function(design) {
  if (!is.null(design$units)) return(lapply(design$units, `[[`, "pieces"))
  lapply(design$groups, function(g) list(list(part = 1L, group = g, at = seq_len(design$normal$K))))
}

## The etas of a matrix of units x columns `x` as one vector by name.
.namedEtas <- function(design, x) {
  E <- design$etaNames[, design$normal$stems, drop = FALSE]
  has <- !is.na(E)
  setNames(x[has], E[has])
}

## The matrix of units x columns of the named etas `etas`, 0 where a unit has no random effect.
.etaMatrix <- function(design, etas) {
  E <- design$etaNames[, design$normal$stems, drop = FALSE]
  out <- matrix(0, nrow(E), ncol(E), dimnames = dimnames(E))
  has <- !is.na(E)
  out[has] <- etas[E[has]]
  out
}

## log|Omega| of the random effects of every unit, from the Cholesky factor `L` over all columns.
.unitLogDet <- function(design, L) {
  d <- 2 * log(diag(L))
  if (is.null(design$units)) return(sum(d))
  vapply(design$units, function(u) sum(d[u$coords]), 0)
}

## The M-step of Omega of every grouping from the second moments of the unit etas, one matrix per unit.
.updateUnits <- function(design, moments, fixed) {
  if (is.null(design$parts)) return(.updateNormal(design, moments, fixed))
  unlist(lapply(seq_along(design$parts), function(k) {
    S <- unlist(lapply(seq_along(moments), function(i) lapply(
      Filter(function(p) p$part == k, design$units[[i]]$pieces), function(p) moments[[i]][p$at, p$at, drop = FALSE])),
      recursive = FALSE)
    .updateNormal(design$parts[[k]], S, fixed)
  }))
}

## The modes and conditional covariances of a fit of the units by the names of the etas, as .emResult() reads
## them for a design of several groupings.
.nestedResult <- function(design, fit) {
  fit$etas <- .namedEtas(design, fit$etaModes)
  fit$etaCovUnits <- lapply(seq_along(design$units), function(i) {
    nm <- unname(design$etaNames[i, design$units[[i]]$coords])
    `dimnames<-`(fit$etaCov[[i]], list(nm, nm))
  })
  fit$etaModes <- fit$etaCov <- NULL
  fit
}


## The modes and Hessians of .innerModes() for the units of a nested design, by the lock-step search
## of the components of FOCEI (focei_units_lockstep()) with derivatives in the etas alone.
.unitModes <- function(design, psi, etaInit, fixed, control = list()) {
  lay <- design$normal
  E <- design$etaNames
  held <- c(psi, fixed[.setdiff(names(fixed), names(psi))])
  Oinv <- chol2inv(t(.choleskyFactor(lay, held)))
  units <- lapply(seq_along(design$units), function(i) {
    u <- design$units[[i]]
    nm <- unname(E[i, u$coords])
    list(conditions = names(u$own), eta = nm, own = lapply(u$own, function(at) nm[at]))
  })
  P <- lapply(design$units, function(u) 2 * Oinv[u$coords, u$coords, drop = FALSE])
  delayedAssign("objs", .conditionObjectives(design))
  dataTerm <- .unitData(design, units, objs, held)
  warm <- lapply(seq_along(units), function(i) unname(etaInit[i, design$units[[i]]$coords]))
  ic <- modifyList(list(rinit = 1, rmax = 10, iterlim = 1000L, mtol = 1e-12, steptol = 1e-8), control)
  w <- focei_units_lockstep(dataTerm, warm, P, ic)
  at <- dataTerm(seq_along(units), lapply(w, as.numeric))
  if (any(vapply(at, is.null, TRUE)))
    stop("em: the prediction fails at the modes of the random effects.", call. = FALSE)
  modes <- etaInit
  for (i in seq_along(units)) modes[i, design$units[[i]]$coords] <- w[[i]]
  H <- Map(function(d, p, u) `dimnames<-`(d$hessian + p, list(u$eta, u$eta)), at, P, units)
  list(modes = modes, H = setNames(H, design$groups))
}
