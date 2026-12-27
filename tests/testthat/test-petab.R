## PEtab importer / exporter: parsers, normalizers and native exports.

## --- interpreter resolution -----------------------------------------------

test_that(".dmod_libsbml_python resolves a usable interpreter", {

  # Not behind .libsbml_works(), which turns every failure into a skip, and with
  # Python uninitialized before the call, since that state is the one under test.
  skip_if_not_installed("reticulate")
  withr::local_envvar(c(DMOD_LIBSBML_PYTHON = NA, DMOD_LIBSBML_OK = NA))

  py <- dMod2:::.dmod_libsbml_python()
  expect_true(nzchar(py))
  expect_true(file.exists(py))
})


## --- pure parser unit tests (no SBML) -------------------------------------

test_that(".petab_parse_parameters splits estimated / fixed and tracks scales", {

  # PEtab v1 writes values and bounds on the linear scale. Estimated parameters
  # and bounds move to the parameter scale; fixed ones stay linear because the
  # scale chain rule wraps only estimated outer parameters.
  df <- data.frame(
    parameterId    = c("a", "b", "c"),
    parameterScale = c("lin", "log10", "log"),
    lowerBound     = c(0, 1e-3, 1e-5),
    upperBound     = c(10, 1e3, 1e5),
    nominalValue   = c(1.0, 100, exp(2)),
    estimate       = c(1L, 1L, 0L),
    stringsAsFactors = FALSE
  )
  pm <- dMod2:::.petab_parse_parameters(df)

  expect_equal(names(pm$pouter), c("a", "b"))
  # pouter on the parameter scale
  expect_equal(unname(pm$pouter), c(1.0, 2.0))
  expect_equal(names(pm$fixed),  c("c"))
  # c is fixed → stays on linear scale (no scale chain rule wraps it).
  expect_equal(unname(pm$fixed["c"]), exp(2))
  expect_equal(pm$scales[["a"]], "lin")
  expect_equal(pm$scales[["b"]], "log10")
  expect_equal(pm$scales[["c"]], "log")
  # bounds on the parameter scale
  expect_equal(unname(pm$lower["b"]), -3)
  expect_equal(unname(pm$upper["b"]), 3)
})


test_that(".petab_parse_observables defaults to lin/normal and parses noise", {

  df <- data.frame(
    observableId      = c("o1", "o2"),
    observableFormula = c("A", "B + offset"),
    noiseFormula      = c("0.5", "1"),
    stringsAsFactors  = FALSE
  )
  om <- dMod2:::.petab_parse_observables(df)
  expect_equal(unname(om$obs_trafo),  c("lin", "lin"))
  expect_equal(unname(om$noise_dist), c("normal", "normal"))
  expect_equal(unname(om$noise),      c("0.5", "1"))
})


test_that(".petab_parse_conditions classifies columns as init / parameter", {

  # Case 0002 shape: a0 is in conditions and is a parameter symbol that also
  # parameterizes species A's initial. It classifies as "parameter".
  df <- data.frame(conditionId = c("c0", "c1"),
                   a0          = c(0.8, 0.9),
                   stringsAsFactors = FALSE)
  ci <- dMod2:::.petab_parse_conditions(df,
          sbml_states       = c("A", "B"),
          sbml_compartments = "compartment",
          sbml_pars         = c("a0", "b0", "k1", "k2", "compartment"))
  expect_equal(ci$col_kind[["a0"]], "parameter")
  expect_equal(ci$override_cols, "a0")

  # init kind: column name is a state itself
  df2 <- data.frame(conditionId = "c0", A = 0.5,
                    stringsAsFactors = FALSE)
  ci2 <- dMod2:::.petab_parse_conditions(df2,
           sbml_states = c("A", "B"),
           sbml_compartments = character(),
           sbml_pars = character())
  expect_equal(ci2$col_kind[["A"]], "init")
})


test_that(".petab_parse_measurements unfolds per-row observableParameters", {

  obs_meta <- list(
    obs   = c(obs_a = "observableParameter1_obs_a * A"),
    noise = c(obs_a = "1"),
    obs_trafo  = c(obs_a = "lin"),
    noise_dist = c(obs_a = "normal")
  )

  # Case 0006 shape: same simulation condition, two different obs param
  # values across two rows.
  df <- data.frame(
    observableId          = c("obs_a", "obs_a"),
    simulationConditionId = c("c0", "c0"),
    time                  = c(0, 10),
    measurement           = c(0.7, 0.1),
    observableParameters  = c("10", "15"),
    stringsAsFactors = FALSE
  )
  mi <- dMod2:::.petab_parse_measurements(df, obs_meta)
  expect_equal(nrow(mi$sub_cond_map), 2L)
  expect_true(all(grepl("^c0__", mi$sub_cond_map$sub_condition)))
  # data is partitioned across sub-conditions:
  expect_equal(sort(unique(mi$data$condition)),
               sort(mi$sub_cond_map$sub_condition))

  # Case 0001 shape: no sub-condition splitting, single condition.
  df2 <- data.frame(
    observableId          = c("obs_a", "obs_a"),
    simulationConditionId = c("c0", "c0"),
    time                  = c(0, 10),
    measurement           = c(0.7, 0.1),
    stringsAsFactors = FALSE
  )
  mi2 <- dMod2:::.petab_parse_measurements(df2, obs_meta)
  expect_equal(nrow(mi2$sub_cond_map), 1L)
  expect_equal(mi2$sub_cond_map$sub_condition, "c0")
})


test_that("readPEtabYaml and readPEtabTables read the bundled Boehm problem", {
  skip_if_not_installed("yaml")
  yaml <- system.file("extdata/petab_boehm/Boehm.yaml", package = "dMod2")

  y <- readPEtabYaml(yaml)
  expect_identical(y$formatVersion, 1L)
  expect_identical(normalizePath(y$baseDir), normalizePath(dirname(yaml)))
  pr <- y$problems[[1]]
  files <- unlist(pr[c("sbmlFile", "conditionFile", "measurementFile", "observableFile")])
  expect_true(all(file.exists(c(y$parameterFile, files))))
  expect_null(pr$experimentFile)

  tabs <- readPEtabTables(yaml)
  expect_identical(tabs$sbmlPath, pr$sbmlFile)
  expect_equal(nrow(tabs$parameters), 11L)
  expect_equal(sum(tabs$parameters$estimate), 9)
  expect_equal(nrow(tabs$conditions), 1L)
  expect_equal(nrow(tabs$measurements), 48L)
  expect_identical(tabs$observables$observableId,
                   c("pSTAT5A_rel", "pSTAT5B_rel", "rSTAT5A_rel"))
  expect_true(all(tabs$measurements$observableId %in% tabs$observables$observableId))
})


## --- end-to-end fixture test (no SBML import required) -------------------
## A hand-built eqnlist for PEtab case 0001, checked against the published solution.

test_that("hand-built case-0001 fixture produces solution-matching llh", {

  # The reaction network of PEtabTests/0001 with a unit compartment.
  nat <- .petab_native()
  x <- nat$x_ab
  g <- nat$g_0
  p <- nat$p_0

  # Data exactly matching _measurements.tsv.
  data <- as.datalist(data.frame(
    name      = c("obs_a", "obs_a"),
    time      = c(0, 10),
    value     = c(0.7, 0.1),
    sigma     = c(0.5, 0.5),
    condition = c("c0", "c0"),
    stringsAsFactors = FALSE
  ))

  prd <- g * x * p
  obj <- normL2(data, prd)

  # Nominal pouter from _parameters.tsv
  pouter <- c(a0 = 1.0, b0 = 0.0, k1 = 0.8, k2 = 0.6)

  out <- obj(pouter, deriv = FALSE)

  # normL2 returns the full Gaussian -2 log L, so it matches -2 * llh of the
  # published solution.
  expect_lt(abs(out$value - (-2 * -0.8475016971318833)), 0.001)
})


test_that("a noise formula that reads a state keeps the objective in the native chain", {
  petab_dir <- .petab_repo_dir()
  if (!nzchar(petab_dir)) skip("PEtabTests/ not found: set DMOD_PETABTESTS to the repo directory")
  if (!.libsbml_works()) skip("libsbml virtualenv not available")
  withr::local_dir(tempdir())
  case <- file.path(tempdir(), "petab_noise_state")
  dir.create(case, showWarnings = FALSE)
  file.copy(list.files(file.path(petab_dir, "0001"), full.names = TRUE), case, overwrite = TRUE)
  writeLines(c("observableId\tobservableFormula\tnoiseFormula", "obs_a\tA\t0.5 * (A + B)"),
             file.path(case, "_observables.tsv"))
  petab <- importPEtab(file.path(case, "_0001.yaml"), backend = "cppDE",
                       modelname = "noise_state", cores = test_cores())
  pars <- c(a0 = 1, b0 = 0, k1 = 0.8, k2 = 0.6)[names(petab$bestfit)]

  native <- withr::with_options(list(dMod2.evaluation = "C++"), petab$obj(pars))
  tree   <- withr::with_options(list(dMod2.evaluation = "R"), petab$obj(pars))
  expect_lt(abs(native$value - (-2 * -0.8475016971318833)), 1e-3)
  expect_equal(native$value, tree$value, tolerance = 1e-10)
  expect_equal(native$gradient[names(pars)], tree$gradient[names(pars)], tolerance = 1e-8)
})


test_that("exportSbml writes added and multiplied event values onto the old value", {

  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  reactions <- addReaction(eqnlist(), "A", "B", "k1*A", "fwd", compartment = "compartment")
  events <- addEvent(NULL, var = "A", time = 2, value = 0.5, method = "add") |>
    addEvent(var = "B", time = 3, value = 2, method = "multiply") |>
    addEvent(var = "A", time = 4, value = 1, method = "replace")
  out_xml <- file.path(tempdir(), "ev_export.xml")
  exportSbml(reactions, parameters = c(k1 = 0.8, compartment = 1), inits = c(A = "1", B = "0"),
             filepath = out_xml, modelID = "ev_export", events = events)

  xml_text <- paste(readLines(out_xml, warn = FALSE), collapse = "\n")
  ev_xml <- regmatches(xml_text, regexpr("<listOfEvents>.*</listOfEvents>", xml_text))
  expect_true(grepl("<plus/>", ev_xml))
  expect_true(grepl("<times/>", ev_xml))
  expect_length(gregexpr("<eventAssignment", ev_xml)[[1]], 3L)

  unlink(out_xml)
})


## --- trafo-aware exportPEtab: pure-R helper unit tests --------------------

test_that(".petab_invariant_states finds the states an equilibration cannot move", {
  el   <- .petab_ac_module()
  init <- c(AC = "1", pAC = "0", ACF = "0.0", cAMP = "0.3", PDE = "1", pPDE = "0")
  inv  <- dMod2:::.petab_invariant_states(el, init, c("Fsk", "kp", "kdp", "kpp", "kpd"))
  expect_setequal(inv$zero, c("pAC", "ACF", "pPDE"))
  expect_setequal(inv$frozen, c("AC", "PDE"))
  expect_equal(inv$idle, c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE))

  red <- dMod2:::.petab_reduce_network(el, c(inv$zero, inv$frozen), inv$idle,
                                       c("Fsk", "kp", "kdp", "kpp", "kpd", inv$zero))
  expect_equal(red$states, "cAMP")
  expect_setequal(setdiff(getSymbols(red$rates), "cAMP"), c("ks", "AC", "xi", "kd", "PDE"))

  # With the input on, ACF is fed and AC moves; PDE still cannot.
  inv <- dMod2:::.petab_invariant_states(el, init, c("kp", "kdp", "kpp", "kpd"))
  expect_setequal(inv$zero, c("pAC", "pPDE"))
  expect_setequal(inv$frozen, "PDE")
  # A state that starts above 0 is never pinned at 0.
  inv <- dMod2:::.petab_invariant_states(el, replace(init, "pAC", "0.2"),
                                         c("Fsk", "kp", "kdp", "kpp", "kpd"))
  expect_setequal(inv$zero, c("ACF", "pPDE"))
  expect_setequal(inv$frozen, c("AC", "pAC", "PDE"))
})


test_that(".petab_strip_param_scale compensates the chain rule per-occurrence", {
  # Clean wrap stays clean (importer chain rule re-wraps it)
  expect_equal(
    dMod2:::.petab_strip_param_scale("10^(K_REFLUX)", c(K_REFLUX = "log10")),
    "K_REFLUX")
  # Steady-state-like product of clean wraps
  expect_equal(
    dMod2:::.petab_strip_param_scale(
      "10^(TCA_CELL) * 10^(K_EXPORT_CANA) / 10^(K_REFLUX)",
      c(TCA_CELL = "log10", K_EXPORT_CANA = "log10", K_REFLUX = "log10")),
    "TCA_CELL * K_EXPORT_CANA/K_REFLUX")
  # Compound expression: bare KM inside is compensated with log10(KM)
  expect_equal(
    dMod2:::.petab_strip_param_scale("10^(KM + 5)", c(KM = "log10")),
    "10^(log10(KM) + 5)")
  # Mixed wrap: clean wrap stripped, bare occurrence compensated
  expect_equal(
    dMod2:::.petab_strip_param_scale("10^(K) + K", c(K = "log10")),
    "K + log10(K)")
  # exp(.) for log scale, with compensation
  expect_equal(
    dMod2:::.petab_strip_param_scale("exp(K)", c(K = "log")),
    "K")
  expect_equal(
    dMod2:::.petab_strip_param_scale("exp(KM + 5)", c(KM = "log")),
    "exp(log(KM) + 5)")
  # lin parameters unchanged
  expect_equal(
    dMod2:::.petab_strip_param_scale("K1 * K2 + offset",
      c(K1 = "log10", K2 = "log10", offset = "lin")),
    "log10(K1) * log10(K2) + offset")
  # Pure numeric literal passes through
  expect_equal(
    dMod2:::.petab_strip_param_scale("0", c()), "0")
  # log10 and log parameters in one expression; a wrap of the other base is no clean wrap
  sc <- c(A = "log10", B = "log", C = "lin")
  expect_equal(
    dMod2:::.petab_strip_param_scale("exp10(A) * exp(B) + 10^((A))/B + 10^(B) - exp(A)", sc),
    "A * B + A/log(B) + 10^(log(B)) - exp(log10(A))")
  expect_equal(
    dMod2:::.petab_strip_param_scale("(10^(A) + C)/(exp((B)) * A^2)", sc),
    "(A + C)/(B * log10(A)^2)")
  # per condition, equal right-hand sides give equal results
  eqs <- list(c1 = c(x = "10^(A)*B", y = "exp(B)"), c2 = c(x = "10^(A)*B", y = "2"))
  expect_equal(dMod2:::.petab_strip_trafo(eqs, sc),
               list(c1 = c(x = "A * log(B)", y = "B"), c2 = c(x = "A * log(B)", y = "2")))
})


test_that(".petab_classify_lhs categorizes per-condition RHSes", {
  conds <- c("c1", "c2")
  stripped <- list(
    c1 = c(s = "1", k = "K", state = "0", iden = "iden", v = "K"),
    c2 = c(s = "1", k = "K", state = "0", iden = "iden", v = "K2"))
  # all-numeric constant
  expect_equal(dMod2:::.petab_classify_lhs(stripped, "s", conds),
               list(kind = "const_numeric", value = 1))
  # all-symbolic constant
  expect_equal(dMod2:::.petab_classify_lhs(stripped, "k", conds),
               list(kind = "const_symbolic", formula = "K"))
  # numeric-zero (state init)
  expect_equal(dMod2:::.petab_classify_lhs(stripped, "state", conds),
               list(kind = "const_numeric", value = 0))
  # identity (RHS == LHS)
  expect_equal(dMod2:::.petab_classify_lhs(stripped, "iden", conds),
               list(kind = "identity"))
  # varying
  res <- dMod2:::.petab_classify_lhs(stripped, "v", conds)
  expect_equal(res$kind, "varying")
  expect_equal(res$per_cond, c(c1 = "K", c2 = "K2"))
  # missing
  expect_equal(dMod2:::.petab_classify_lhs(stripped, "absent", conds),
               list(kind = "missing"))
})


test_that(".petab_classify_lhs collapses 10^0 -> 1 via eval_constant", {
  conds <- c("c1", "c2")
  stripped <- list(c1 = c(s = "10^0"), c2 = c(s = "10^0"))
  res <- dMod2:::.petab_classify_lhs(stripped, "s", conds)
  expect_equal(res, list(kind = "const_numeric", value = 1))
})


## --- trafo-aware exportPEtab: native roundtrip ----------------------------


test_that("native exportPEtab roundtrips outer pouter on log10 scale (1-cond)", {

  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  # Tiny 2-state model, single condition.
  nat <- .petab_native()
  reactions <- nat$ab
  obs       <- nat$obs_ab
  x_native  <- nat$x_ab
  g_native  <- nat$g_ab
  p_native  <- nat$p_rt1

  data <- as.datalist(data.frame(
    name = c("obs_a", "obs_b"), time = c(1, 1),
    value = c(0.5, 0.3), sigma = c(1, 1),
    condition = c("c1", "c1"), stringsAsFactors = FALSE))

  pouter <- c(A = -1, B = -1, K1 = -1, K2 = -1)
  obj_native <- normL2(data, g_native * x_native * p_native)

  out_dir <- file.path(tempdir(), "petab_rt1")
  yaml_out <- exportPEtab(
    data = data, reactions = reactions, observables = obs,
    p = p_native, pouter = pouter,
    parameterScale = "log10", modelID = "rt1_export",
    formatVersion = "1", dir = out_dir, overwrite = TRUE)

  petab <- importPEtab(yaml_out, backend = "deSolve",
                       modelname = "rt1_imp", cores = test_cores())


  v_native <- obj_native(pouter, deriv = FALSE)$value
  v_petab  <- petab$obj(.init_ids(pouter)[names(petab$bestfit)], deriv = FALSE)$value
  expect_lt(abs(v_native - v_petab), 1e-3)

  unlink("rt1_*"); unlink("*.c"); unlink("*.cpp")
  unlink("*.o"); unlink("*.so")
})


test_that("exportPEtab writes a Pimpl() steady state and events at time 0", {

  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  nat <- .petab_native()
  data <- as.datalist(data.frame(
    name = "obs_b", time = c(1, 5, 1, 5), value = c(0.4, 0.5, 0.9, 1.2), sigma = 0.1,
    condition = c("rest", "rest", "dosed", "dosed"), stringsAsFactors = FALSE))
  pouter <- c(k0 = log(0.2), k1 = log(0.5), k2 = log(0.3), total_1 = log(2))
  prd <- nat$g_ss * nat$x_ss * nat$p_ss_eq * nat$p_ss
  v_native <- normL2(data, prd)(c(pouter, s = log(1.5)), deriv = FALSE)$value

  for (v in c("1", "2.0.0")) {
    yaml <- suppressWarnings(exportPEtab(
      data = data, reactions = nat$ss, observables = nat$g_ss, p = nat$p_ss, pouter = pouter,
      fixed = c(s = 1.5), steadyState = nat$p_ss_eq, events = nat$ev_ss, modelID = "ss_export",
      formatVersion = v, dir = file.path(tempdir(), paste0("petab_ss_", v)), overwrite = TRUE))
    petab <- importPEtab(yaml, backend = "deSolve", modelname = paste0("ss_imp_", v),
                         cores = test_cores())
    expect_equal(petab$obj(petab$bestfit, deriv = FALSE)$value, v_native, tolerance = 1e-6)
  }
  expect_error(exportPEtab(
    data = data, reactions = nat$ss, observables = nat$g_ss, p = nat$p_ss, pouter = pouter,
    fixed = c(s = 1.5), steadyState = nat$p_ss_eq,
    events = addEvent(NULL, var = "u", time = 1, value = "dose", method = "replace"),
    dir = file.path(tempdir(), "petab_ss_late"), overwrite = TRUE), "time 0")
})


test_that("exportPEtab reads the observables of a Y()-built observation function", {

  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  nat <- .petab_native()
  data <- as.datalist(data.frame(
    name = c("obs_a", "obs_b"), time = c(1, 1),
    value = c(0.5, 0.3), sigma = c(1, 1),
    condition = c("c1", "c1"), stringsAsFactors = FALSE))

  out_dir <- file.path(tempdir(), "petab_yobs")
  exportPEtab(
    data = data, reactions = nat$ab, observables = nat$g_ab,
    p = nat$p_rt1, pouter = c(A = -1, B = -1, K1 = -1, K2 = -1),
    parameterScale = "log10", modelID = "yobs_export",
    formatVersion = "1", dir = out_dir, overwrite = TRUE)

  tab <- read.delim(file.path(out_dir, "observables_yobs_export.tsv"), stringsAsFactors = FALSE)
  expect_setequal(tab$observableId, names(nat$obs_ab))
  expect_equal(gsub(" ", "", tab$observableFormula[match(names(nat$obs_ab), tab$observableId)]),
               gsub(" ", "", unname(as.character(nat$obs_ab))))
})


test_that("native exportPEtab roundtrips per-condition k override (2-cond)", {

  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  nat <- .petab_native()
  reactions <- nat$a
  obs       <- nat$obs_a
  x_native  <- nat$x_a
  g_native  <- nat$g_a
  p_native  <- nat$p_rt2

  data <- as.datalist(data.frame(
    name = c("obs_a", "obs_a"), time = c(1, 1),
    value = c(0.5, 0.5), sigma = c(1, 1),
    condition = c("closed", "open"), stringsAsFactors = FALSE))

  pouter <- c(A = -1, B = -1, K = -1, K_OPEN = -0.5)
  obj_native <- normL2(data, g_native * x_native * p_native)

  out_dir <- file.path(tempdir(), "petab_rt2")
  yaml_out <- exportPEtab(
    data = data, reactions = reactions, observables = obs,
    p = p_native, pouter = pouter,
    parameterScale = "log10", modelID = "rt2_export",
    formatVersion = "1", dir = out_dir, overwrite = TRUE)

  petab <- importPEtab(yaml_out, backend = "deSolve",
                       modelname = "rt2_imp", cores = test_cores())

  v_native <- obj_native(pouter, deriv = FALSE)$value
  v_petab  <- petab$obj(.init_ids(pouter)[names(petab$bestfit)], deriv = FALSE)$value
  expect_lt(abs(v_native - v_petab), 1e-3)

  unlink("rt2_*"); unlink("*.c"); unlink("*.cpp")
  unlink("*.o"); unlink("*.so")
})


test_that("exportPEtab writes compartment volumes that the trafo sets per condition", {

  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  d <- data.frame(name = "Bobs", time = c(1, 2, 5), value = c(0.1, 0.2, 0.3), sigma = 0.1)
  data <- datalist(c1 = d, c2 = d)
  pp <- c(k0 = -2, k1 = -1, k2 = -0.5, s = 0, A0 = 0)
  # Volumes as own symbols and as the compartment ids, the latter written as compartment columns.
  for (v in list(c(cyt = "Vcyt", nuc = "Vnuc"), c(cyt = "cyt", nuc = "nuc"))) {
    f <- addReaction(eqnlist(), "A", "", "k0 * A", compartment = "cyt") |>
      addReaction("A", "B", "k1 * A", compartment = "nuc", rateCompartment = "cyt") |>
      addReaction("B", "A", "k2 * B", rateCompartment = "nuc")
    f <- do.call(setCompartmentVolume, c(list(f), as.list(v)))
    base <- c(k0 = "10^k0", k1 = "10^k1", k2 = "10^k2", s = "10^s", A = "10^A0", B = "0")
    tr <- list(c1 = eqnvec(c(base, setNames(c("0.4", "0.275"), v))),
               c2 = eqnvec(c(base, setNames(c("11.56", "2.15"), v))))
    tag <- v[["cyt"]]
    p <- P(tr, modelname = paste0("cvol_p_", tag), compile = FALSE)
    x <- Xs(odemodel(f, modelname = paste0("cvol_x_", tag), backend = "deSolve", compile = FALSE))
    g <- Y(c(Bobs = "s * B"), f, modelname = paste0("cvol_g_", tag), compile = FALSE)
    compile(g, x, p, output = paste0("cvol_", tag), cores = test_cores())
    direct <- normL2(data, g * x * p)(pp, deriv = FALSE)$value
    yml <- exportPEtab(data, f, c(Bobs = "s * B"), p, pp, parameterScale = "log10",
                       dir = file.path(tempdir(), paste0("petab_cvol_", tag)),
                       formatVersion = "1", overwrite = TRUE)
    q <- importPEtab(yml, backend = "deSolve", modelname = paste0("cvol_imp_", tag),
                     cores = test_cores())
    expect_equal(q$obj(q$bestfit[names(pp)], deriv = FALSE)$value, direct, tolerance = 1e-6)
  }

  unlink("cvol_*"); unlink("*.c"); unlink("*.cpp"); unlink("*.o"); unlink("*.so")
})


test_that("exportPEtab writes priors to the parameter table", {

  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  f <- addReaction(eqnlist(), "", "A", "k") |> addReaction("A", "", "d*A")
  p <- P(list(c1 = eqnvec(A = "0", k = "10^k", d = "d")), modelname = "prexp_p", compile = FALSE)
  data <- datalist(c1 = data.frame(name = "y", time = 1:3, value = 1, sigma = 0.1))
  pars <- c(k = -0.5, d = 0.8)
  export <- function(priors, tag) {
    # Bounds wide enough that the truncation of the priors does not show.
    yml <- exportPEtab(data, f, c(y = "A"), p, pars, priors = priors,
                       lower = c(k = -30, d = -100), upper = c(k = 30, d = 100),
                       parameterScale = c(k = "log10", d = "lin"),
                       dir = file.path(tempdir(), paste0("petab_prexp_", tag)),
                       formatVersion = "1", overwrite = TRUE)
    importPEtab(yml, backend = "deSolve", modelname = paste0("prexp_", tag), cores = test_cores())
  }
  pr <- data.frame(parameterId = c("k", "d"), distribution = c("parameterScaleNormal", "laplace"),
                   parameters = c("0;2", "1;0.5"))
  with_prior <- export(pr, "a")
  without    <- export(NULL, "b")
  diff <- with_prior$obj(pars, deriv = FALSE)$value - without$obj(pars, deriv = FALSE)$value
  expect_equal(diff, -2 * (dnorm(-0.5, 0, 2, log = TRUE) + log(1 / (2 * 0.5)) - abs(0.8 - 1) / 0.5),
               tolerance = 1e-8)

  unlink("prexp_*"); unlink("*.c"); unlink("*.cpp"); unlink("*.o"); unlink("*.so")
})


test_that("a preequilibration condition may set a model parameter to an estimated parameter", {

  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  f <- addReaction(eqnlist(), "", "A", "k*u") |> addReaction("A", "", "d*A")
  tr <- list(c1 = eqnvec(A = "0", k = "exp(k)",  d = "exp(d)", u = "1"),
             c2 = eqnvec(A = "0", k = "exp(k2)", d = "exp(d)", u = "2"))
  p <- P(tr, modelname = "peqpar_p", compile = FALSE)
  data <- datalist(c1 = data.frame(name = "y", time = 1:3, value = 1, sigma = 0.1),
                   c2 = data.frame(name = "y", time = 1:3, value = 2, sigma = 0.1))
  yml <- exportPEtab(data, f, c(y = "A"), p, c(k = 0.3, d = 0, k2 = 0.5),
                     dir = file.path(tempdir(), "petab_peqpar"), formatVersion = "1",
                     overwrite = TRUE)
  files <- yaml::read_yaml(yml)$problems[[1]]
  cf <- file.path(dirname(yml), files$condition_files[[1]])
  mf <- file.path(dirname(yml), files$measurement_files[[1]])
  ct <- read.delim(cf, colClasses = "character")
  m  <- read.delim(mf, colClasses = "character")
  m$preequilibrationConditionId <- paste0("pre_", m$simulationConditionId)
  write.table(m, mf, sep = "\t", quote = FALSE, row.names = FALSE)

  # The same preequilibration once by parameter id, once by the linear value at the point.
  value_at <- function(pre_k, name) {
    pre <- ct; pre$conditionId <- paste0("pre_", ct$conditionId); pre$u <- "1"; pre$k <- pre_k
    write.table(rbind(ct, pre), cf, sep = "\t", quote = FALSE, row.names = FALSE)
    q <- importPEtab(yml, backend = "deSolve", modelname = name,
                     cores = test_cores())
    q$obj(q$bestfit, deriv = FALSE)$value
  }
  by_id    <- value_at(ct$k, "peqpar_id")
  by_value <- value_at(as.character(exp(c(0.3, 0.5))), "peqpar_value")
  expect_equal(by_id, by_value, tolerance = 1e-6)

  unlink("peqpar_*"); unlink("*.c"); unlink("*.cpp"); unlink("*.o"); unlink("*.so")
})


test_that("a parameter declared under a placeholder name stays a parameter", {

  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  f <- addReaction(eqnlist(), "", "A", "k") |> addReaction("A", "", "d*A")
  p <- P(list(c1 = eqnvec(A = "0", k = "exp(k)", d = "exp(d)")), modelname = "phname_p",
         compile = FALSE)
  data <- datalist(c1 = data.frame(name = "y", time = 1:3, value = 1, sigma = 0.1))
  yml <- exportPEtab(data, f, c(y = "A"), p, c(k = 0, d = 0),
                     dir = file.path(tempdir(), "petab_phname"), formatVersion = "1",
                     overwrite = TRUE)
  q <- importPEtab(yml, backend = "deSolve", modelname = "phname_a", cores = test_cores())
  by_row <- q$obj(q$bestfit, deriv = FALSE)$value

  # The noise placeholder becomes a declared parameter at the value the rows gave.
  files <- yaml::read_yaml(yml)$problems[[1]]
  mf <- file.path(dirname(yml), files$measurement_files[[1]])
  pf <- file.path(dirname(yml), yaml::read_yaml(yml)$parameter_file)
  m <- read.delim(mf); m$noiseParameters <- NULL
  write.table(m, mf, sep = "\t", quote = FALSE, row.names = FALSE)
  pt <- read.delim(pf)
  pt <- rbind(pt, data.frame(parameterId = "noiseParameter1_y", parameterScale = "lin",
                             lowerBound = 1e-3, upperBound = 10, nominalValue = 0.1, estimate = 1))
  write.table(pt, pf, sep = "\t", quote = FALSE, row.names = FALSE)
  q <- importPEtab(yml, backend = "deSolve", modelname = "phname_b", cores = test_cores())
  by_par <- q$obj(q$bestfit, deriv = FALSE)$value
  expect_equal(by_par, by_row, tolerance = 1e-8)

  unlink("phname_*"); unlink("*.c"); unlink("*.cpp"); unlink("*.o"); unlink("*.so")
})


test_that("exportPEtab errors on undeclared free symbol after strip", {

  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  reactions <- eqnlist() %>%
    addReaction("A", "B", rate = "k*A", description = "fwd")
  m <- odemodel(reactions, modelname = "err1_ode", compile = FALSE,
                backend = "deSolve")
  x <- Xs(m)
  obs <- eqnvec(obs_a = "A")
  g <- Y(obs, f = x, compile = FALSE, modelname = "err1_obs",
         attachInput = FALSE)
  trafo <- as.eqnvec(c(A = "10^(A)", B = "10^(B)",
                       k = "10^(K) + UNDECLARED"))
  p <- P(trafo, condition = "c1", compile = FALSE, modelname = "err1_par")

  data <- as.datalist(data.frame(
    name = "obs_a", time = 1, value = 0.5, sigma = 1, condition = "c1",
    stringsAsFactors = FALSE))

  # exportPEtab emits an informational warning when parameterScale is supplied
  # to a v2 export (it is ignored on disk). The test only cares about the error.
  suppressWarnings(expect_error(
    exportPEtab(data = data, reactions = reactions, observables = obs,
                p = p, pouter = c(A = 0, B = 0, K = -1),
                parameterScale = "log10",
                dir = tempfile("err1_"), overwrite = TRUE),
    "undeclared symbol"))

  unlink("err1_*"); unlink("*.c"); unlink("*.cpp")
  unlink("*.o"); unlink("*.so")
})


test_that("native exportPEtab roundtrips per-row sigma via noiseParameters column", {

  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  nat <- .petab_native()
  reactions <- nat$a
  obs <- nat$obs_a
  x   <- nat$x_a
  g   <- nat$g_a
  p   <- nat$p_sig

  # Three measurements with three different sigmas exercise the
  # noiseParameter1_<obsId> placeholder and the per-row noiseParameters path.
  data <- as.datalist(data.frame(
    name = "obs_a", time = c(1, 2, 3),
    value = c(0.5, 0.3, 0.2), sigma = c(0.5, 1.0, 2.0),
    condition = "c1", stringsAsFactors = FALSE))

  pouter <- c(A = 0, B = 0, K = -1)
  obj_native <- normL2(data, g * x * p)

  out_dir <- file.path(tempdir(), "petab_rt_sig")
  yaml_out <- exportPEtab(
    data = data, reactions = reactions, observables = obs,
    p = p, pouter = pouter,
    parameterScale = "log10", modelID = "rt_sig_export",
    formatVersion = "1", dir = out_dir, overwrite = TRUE)

  petab <- importPEtab(yaml_out, backend = "deSolve",
                       modelname = "rt_sig_imp", cores = test_cores())
  v_native <- obj_native(pouter, deriv = FALSE)$value
  v_petab  <- petab$obj(.init_ids(pouter)[names(petab$bestfit)], deriv = FALSE)$value
  expect_lt(abs(v_native - v_petab), 1e-3)

  unlink("rt_sig_*"); unlink("*.c"); unlink("*.cpp")
  unlink("*.o"); unlink("*.so")
})


test_that("native exportPEtab roundtrips compound trafos like 10^(KM + 5)", {

  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  # A compound rate mapping takes the chain-rule compensation path, not the strip path.
  nat <- .petab_native()
  reactions <- nat$a
  obs <- nat$obs_a
  x   <- nat$x_a
  g   <- nat$g_a
  p   <- nat$p_rt3

  data <- as.datalist(data.frame(
    name = "obs_a", time = 1, value = 0.5, sigma = 1, condition = "c1",
    stringsAsFactors = FALSE))

  pouter <- c(A = 0, B = 0, K = -1)
  obj_native <- normL2(data, g * x * p)

  out_dir <- file.path(tempdir(), "petab_rt3")
  # v1 has no expressions in conditions.tsv; dMod reads them back.
  expect_warning(yaml_out <- exportPEtab(
    data = data, reactions = reactions, observables = obs,
    p = p, pouter = pouter,
    parameterScale = "log10", modelID = "rt3_export",
    formatVersion = "1", dir = out_dir, overwrite = TRUE),
    "only numbers and parameter ids")

  petab <- importPEtab(yaml_out, backend = "deSolve",
                       modelname = "rt3_imp", cores = test_cores())
  v_native <- obj_native(pouter, deriv = FALSE)$value
  v_petab  <- petab$obj(.init_ids(pouter)[names(petab$bestfit)], deriv = FALSE)$value
  expect_lt(abs(v_native - v_petab), 1e-3)

  unlink("rt3_*"); unlink("*.c"); unlink("*.cpp")
  unlink("*.o"); unlink("*.so")
})


test_that("exportPEtab rejects self-referencing assignments", {
  expect_error(
    dMod2:::.petab_check_self_refs(list(A = "exp(A)"),
                                   data.frame(conditionId = "C1")),
    "initialAssignment A = exp\\(A\\)")
  expect_error(
    dMod2:::.petab_check_self_refs(list(),
                                   data.frame(conditionId = "C1",
                                              k1 = "exp(k1)")),
    "condition k1 = exp\\(k1\\)")
  expect_true(dMod2:::.petab_check_self_refs(
    list(A = "init_A"), data.frame(conditionId = "C1", k1 = "exp(logk1)")))
})


## --- PEtab v2 (no-SBML pure-parser tests) ---------------------------------

test_that(".petab_v2_normalize_tables converts a single-condition v2 problem", {
  tables <- list(
    parameters = data.frame(
      parameterId  = c("k1", "k2", "init_a"),
      lowerBound   = c(1e-5, 1e-5, 0),
      upperBound   = c(1e3,  1e3,  10),
      nominalValue = c(0.1, 0.5, 1.0),
      estimate     = c("true", "true", "false"),
      stringsAsFactors = FALSE),
    observables = data.frame(
      observableId           = c("o1"),
      observableFormula      = c("A * scale + offset"),
      observablePlaceholders = c("scale;offset"),
      noiseFormula           = c("sigma"),
      noiseDistribution      = c("log-normal"),
      noisePlaceholders      = c("sigma"),
      stringsAsFactors = FALSE),
    conditions = data.frame(
      conditionId = c("c1", "c1"),
      targetId    = c("a0", "k_in"),
      targetValue = c("init_a", "0.4"),
      stringsAsFactors = FALSE),
    measurements = data.frame(
      observableId = c("o1", "o1"),
      experimentId = c("exp1", "exp1"),
      time         = c(0, 10),
      measurement  = c(1.0, 0.6),
      observableParameters = c("1.5;0", "1.5;0"),
      noiseParameters      = c("0.1", "0.1"),
      stringsAsFactors = FALSE),
    experiments = data.frame(
      experimentId = c("exp1"),
      time         = c("0"),
      conditionId  = c("c1"),
      stringsAsFactors = FALSE),
    mapping     = NULL,
    sbmlPath   = "ignored.xml",
    formatVersion = 2L)

  out <- dMod2:::.petab_v2_normalize_tables(tables)

  # parameters: parameterScale synthesized; estimate coerced to 1/0.
  expect_true("parameterScale" %in% colnames(out$parameters))
  expect_equal(unique(out$parameters$parameterScale), "lin")
  expect_equal(out$parameters$estimate, c(1L, 1L, 0L))

  # observables: log-normal split into log + normal; placeholders rewritten.
  expect_equal(out$observables$observableTransformation, "log")
  expect_equal(out$observables$noiseDistribution, "normal")
  expect_match(out$observables$observableFormula,
               "observableParameter1_o1.*observableParameter2_o1")
  expect_match(out$observables$noiseFormula,
               "^noiseParameter1_o1$")

  # conditions: long → wide.
  expect_equal(sort(setdiff(colnames(out$conditions), "conditionId")),
               c("a0", "k_in"))
  r <- which(out$conditions$conditionId == "c1")
  expect_equal(out$conditions$a0[r],   "init_a")
  expect_equal(out$conditions$k_in[r], "0.4")

  # measurements: experimentId rewritten.
  expect_equal(out$measurements$simulationConditionId,
               c("c1", "c1"))
  expect_equal(out$measurements$preequilibrationConditionId,
               c("", ""))
  expect_false("experimentId" %in% colnames(out$measurements))
})


test_that(".petab_v2_normalize_tables handles preequilibration via 2-period experiments", {
  tables <- list(
    parameters = data.frame(parameterId = "k", lowerBound = 0, upperBound = 1,
                            nominalValue = 0.5, estimate = "true",
                            stringsAsFactors = FALSE),
    observables = data.frame(observableId = "o1", observableFormula = "A",
                             noiseFormula = "1",
                             noiseDistribution = "normal",
                             stringsAsFactors = FALSE),
    conditions = data.frame(
      conditionId = c("c_pre", "c_sim"),
      targetId    = c("a0", "a0"),
      targetValue = c("5",  "1"),
      stringsAsFactors = FALSE),
    measurements = data.frame(
      observableId = "o1", experimentId = "exp_with_pre",
      time = 5, measurement = 0.7,
      stringsAsFactors = FALSE),
    experiments = data.frame(
      experimentId = c("exp_with_pre", "exp_with_pre"),
      time         = c("-inf",         "0"),
      conditionId  = c("c_pre",        "c_sim"),
      stringsAsFactors = FALSE),
    mapping     = NULL,
    sbmlPath   = "ignored.xml",
    formatVersion = 2L)

  out <- dMod2:::.petab_v2_normalize_tables(tables)
  expect_equal(out$measurements$simulationConditionId,        "c_sim")
  expect_equal(out$measurements$preequilibrationConditionId,  "c_pre")
})


test_that(".petab_v2_normalize_tables turns later periods into switches", {
  tables <- list(
    parameters = data.frame(parameterId = "k", lowerBound = 0, upperBound = 1,
                            nominalValue = 0.5, estimate = "true",
                            stringsAsFactors = FALSE),
    observables = data.frame(observableId = "o1", observableFormula = "A",
                             noiseFormula = "1",
                             noiseDistribution = "normal",
                             stringsAsFactors = FALSE),
    conditions = data.frame(conditionId = c("c1", "c2", "c3"),
                            targetId = c("a0", "a0", "a0"),
                            targetValue = c("1", "2", "3"),
                            stringsAsFactors = FALSE),
    measurements = data.frame(observableId = "o1", experimentId = "e",
                              time = 0, measurement = 1,
                              stringsAsFactors = FALSE),
    experiments = data.frame(experimentId = rep("e", 3),
                             time = c("-inf", "0", "5"),
                             conditionId = c("c1", "c2", "c3"),
                             stringsAsFactors = FALSE),
    mapping = NULL, sbmlPath = "x", formatVersion = 2L)
  out <- dMod2:::.petab_v2_normalize_tables(tables)
  expect_equal(out$measurements$preequilibrationConditionId, "c1")
  expect_equal(out$measurements$simulationConditionId,       "c2")
  expect_equal(unname(out$startTimes["c2"]), 0)
  expect_equal(out$switches[["c2"]],
               data.frame(time = 5, conditionId = "c3",
                          stringsAsFactors = FALSE))
})


test_that(".petab_v2_normalize_tables applies mapping table substitutions", {
  tables <- list(
    parameters = data.frame(parameterId = c("species_a_init", "k"),
                            lowerBound = c(0, 0), upperBound = c(10, 10),
                            nominalValue = c(1, 0.5),
                            estimate = c("false", "true"),
                            stringsAsFactors = FALSE),
    observables = data.frame(observableId = "o1",
                             observableFormula = "species_a",
                             noiseFormula = "1",
                             noiseDistribution = "normal",
                             stringsAsFactors = FALSE),
    conditions = data.frame(conditionId = "c1",
                            targetId = "species_a",
                            targetValue = "species_a_init",
                            stringsAsFactors = FALSE),
    measurements = data.frame(observableId = "o1", experimentId = "exp",
                              time = 0, measurement = 1,
                              stringsAsFactors = FALSE),
    experiments = data.frame(experimentId = "exp", time = "0",
                             conditionId = "c1",
                             stringsAsFactors = FALSE),
    mapping = data.frame(petabEntityId = "species_a",
                         modelEntityId = "A_internal",
                         stringsAsFactors = FALSE),
    sbmlPath = "x", formatVersion = 2L)
  out <- dMod2:::.petab_v2_normalize_tables(tables)
  expect_equal(out$observables$observableFormula, "A_internal")
  # condition target column renamed to model entity name
  expect_true("A_internal" %in% colnames(out$conditions))
})


test_that("readPEtabYaml dispatches v1 vs v2 schema", {
  td <- tempfile("petab_v2_"); dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  writeLines("conditionId\ttargetId\ttargetValue\nc1\ta0\t1\n",
             file.path(td, "conditions.tsv"))
  writeLines("experimentId\ttime\tconditionId\nexp\t0\tc1\n",
             file.path(td, "experiments.tsv"))
  writeLines("observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\no1\tA\t1\tnormal\n",
             file.path(td, "observables.tsv"))
  writeLines("observableId\texperimentId\ttime\tmeasurement\no1\texp\t0\t1\n",
             file.path(td, "measurements.tsv"))
  writeLines("parameterId\tlowerBound\tupperBound\tnominalValue\testimate\nk\t0\t1\t0.5\ttrue\n",
             file.path(td, "parameters.tsv"))
  writeLines("<sbml/>", file.path(td, "model.xml"))

  yaml::write_yaml(list(
    format_version    = "2.0.0",
    parameter_files   = list("parameters.tsv"),
    model_files       = list(my_model = list(location = "model.xml",
                                             language = "sbml")),
    observable_files  = list("observables.tsv"),
    measurement_files = list("measurements.tsv"),
    condition_files   = list("conditions.tsv"),
    experiment_files  = list("experiments.tsv")
  ), file.path(td, "problem.yaml"))

  m <- readPEtabYaml(file.path(td, "problem.yaml"))
  expect_identical(m$formatVersion, 2L)
  expect_equal(m$problems[[1]]$modelID, "my_model")
  expect_match(m$problems[[1]]$sbmlFile,        "model\\.xml$")
  expect_match(m$problems[[1]]$experimentFile,  "experiments\\.tsv$")
  expect_null(m$problems[[1]]$mappingFile)
})


test_that("exportSbml refuses a compartment sized by the compartment symbol without a value", {
  if (!.libsbml_works()) skip("libsbml virtualenv not available")
  reactions <- eqnlist() %>%
    addReaction("A", "B", "k*A", "A to B") %>%
    assignCompartment(A = "cell", B = "cell", volume = "cell")
  expect_error(exportSbml(reactions, parameters = c(k = 1), inits = c(A = 1, B = 0),
                          filepath = tempfile(fileext = ".xml")),
               "no size for compartment `cell`")
})


test_that("v1 camel-case prior names parse like their v2 spellings", {
  df <- data.frame(parameterId = c("a", "b"), estimate = 1L,
                   objectivePriorType = c("logNormal", "logLaplace"),
                   objectivePriorParameters = c("0;1", "0;2"))
  specs <- dMod2:::.petab_parse_priors(df, c(a = "lin", b = "lin"))
  expect_equal(vapply(specs, `[[`, character(1), "dist"),
               c(a = "log-normal", b = "log-laplace"))
  expect_equal(vapply(specs, `[[`, character(1), "declared"),
               c(a = "logNormal", b = "logLaplace"))
})


test_that("a prior on the parameter scale is truncated on that scale", {
  df <- data.frame(parameterId = "k", estimate = 1L, lowerBound = 1e-5,
                   upperBound = 1e3, objectivePriorType = "parameterScaleNormal",
                   objectivePriorParameters = "-4;3")
  sp <- dMod2:::.petab_parse_priors(df, c(k = "log10"))$k
  expect_equal(c(sp$lower, sp$upper), c(-5, 3))
})

test_that("a plain prior on a log-scale parameter is the density at the linear value", {
  df <- data.frame(parameterId = c("k", "v", "w"), estimate = 1L,
                   objectivePriorType = c("logNormal", "normal", "gamma"),
                   objectivePriorParameters = c("0.5;0.8", "2;1", "2;1.5"))
  specs <- dMod2:::.petab_parse_priors(df, c(k = "log10", v = "log", w = "lin"))
  expect_equal(vapply(specs, `[[`, character(1), "scale"), c(k = "log10", v = "log", w = "lin"))
  pf <- dMod2:::.petab_prior_objective(specs)
  u <- c(k = 0.3, v = 0.4, w = 1.7)
  out <- pf(u, deriv = TRUE)
  # PEtab's convention: the linear density at 10^u or exp(u), no Jacobian term
  minus2 <- function(u) -2 * (stats::dlnorm(10^u[["k"]], 0.5, 0.8, log = TRUE) +
                                stats::dnorm(exp(u[["v"]]), 2, 1, log = TRUE) +
                                stats::dgamma(u[["w"]], shape = 2, scale = 1.5, log = TRUE))
  expect_equal(out$value, minus2(u), tolerance = 1e-12)
  expect_equal(unname(out$gradient), numDeriv::grad(minus2, u), tolerance = 1e-7)
  expect_equal(unname(out$hessian), numDeriv::hessian(minus2, u), tolerance = 1e-6, ignore_attr = TRUE)
})


test_that("a prior term honors hessian = FALSE", {
  # A missing Hessian tells a caller that a reverse-swept term cannot produce
  # one, so a term asked for none must not return a zero matrix.
  specs <- list(list(id = "a", dist = "normal", pars = c(0, 1),
                     lower = -Inf, upper = Inf))
  pf <- dMod2:::.petab_prior_objective(specs)
  pars <- c(a = 0.3, b = 1.1)

  full <- pf(pars, deriv = TRUE)
  expect_false(is.null(full$hessian))
  expect_equal(dim(full$hessian), c(2L, 2L))

  none <- pf(pars, deriv = TRUE, hessian = FALSE)
  expect_null(none$hessian)
  expect_equal(none$gradient, full$gradient)
  expect_equal(none$value, full$value)

  # Through the sum: a term that declares `sweep` is asked for a Hessian, one
  # that does not is asked for none.
  base <- constraintL2(c(a = 0, b = 0), sigma = 1)
  total <- base + pf
  expect_null(total(pars, deriv = TRUE, hessian = FALSE)$hessian)
})


test_that("importSbml takes the initial assignment of a constant parameter", {
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  # COPASI writes `pcopy := p` as an initial assignment; a condition that sets
  # `p` has to reach the rate through it (Laske_PLOSComputBiol2019).
  f <- tempfile(fileext = ".xml")
  writeLines(c(
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">',
    '<model id="ia"><listOfCompartments>',
    '<compartment id="c" size="1" constant="true" spatialDimensions="3"/></listOfCompartments>',
    '<listOfSpecies><species id="A" compartment="c" initialConcentration="2" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>',
    '<listOfParameters><parameter id="p" value="3" constant="true"/>',
    '<parameter id="pcopy" value="99" constant="true"/>',
    '<parameter id="a0" value="99" constant="true"/></listOfParameters>',
    '<listOfInitialAssignments>',
    '<initialAssignment symbol="pcopy"><math xmlns="http://www.w3.org/1998/Math/MathML"><ci> p </ci></math></initialAssignment>',
    '<initialAssignment symbol="a0"><math xmlns="http://www.w3.org/1998/Math/MathML"><ci> A </ci></math></initialAssignment>',
    '</listOfInitialAssignments>',
    '<listOfReactions><reaction id="r1" reversible="false"><listOfReactants>',
    '<speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>',
    '<kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci> pcopy </ci><ci> a0 </ci><ci> A </ci></apply></math></kineticLaw>',
    '</reaction></listOfReactions></model></sbml>'), f)
  m <- importSbml(f)
  syms <- getSymbols(m$reactions$rates)
  expect_true("p" %in% syms)
  expect_false(any(c("pcopy", "a0") %in% syms))
  expect_false(any(c("pcopy", "a0") %in% names(m$pars)))
})


test_that("importSbml splits a net kinetic law into two reactions and keeps a switch in one", {

  if (!.libsbml_works()) skip("libsbml virtualenv not available")
  withr::local_dir(tempdir())
  f <- tempfile(fileext = ".xml")
  writeLines(c(
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">',
    '<model id="net"><listOfCompartments>',
    '<compartment id="cyt" size="2" constant="true" spatialDimensions="3"/>',
    '<compartment id="nuc" size="0.5" constant="true" spatialDimensions="3"/></listOfCompartments>',
    '<listOfSpecies>',
    '<species id="A" compartment="cyt" initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>',
    '<species id="B" compartment="nuc" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>',
    '<listOfParameters><parameter id="kf" value="3" constant="true"/>',
    '<parameter id="kr" value="5" constant="true"/><parameter id="ks" value="2" constant="true"/>',
    '<parameter id="b" value="0" constant="true"/></listOfParameters>',
    '<listOfReactions><reaction id="r1" reversible="true"><listOfReactants>',
    '<speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>',
    '<listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>',
    '<kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci> cyt </ci>',
    '<apply><minus/><apply><times/><ci> kf </ci><ci> A </ci></apply>',
    '<apply><times/><ci> kr </ci><ci> B </ci></apply></apply></apply></math></kineticLaw>',
    '</reaction><reaction id="r2" reversible="false"><listOfProducts>',
    '<speciesReference species="A" stoichiometry="1" constant="true"/></listOfProducts>',
    '<kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci> cyt </ci><ci> ks </ci>',
    '<apply><minus/><cn> 1 </cn><ci> b </ci></apply></apply></math></kineticLaw>',
    '</reaction></listOfReactions></model></sbml>'), f)
  m <- importSbml(f)
  expect_equal(nrow(m$reactions$smatrix), 3L)
  rhs <- as.eqnvec(m$reactions)
  vals <- list(A = 0.7, B = 0.3, kf = 3, kr = 5, ks = 2, b = 0.25, cyt = 2, nuc = 0.5)
  at <- function(e) eval(parse(text = e), vals)
  expect_equal(at(rhs[["A"]]), -(3 * 0.7 - 5 * 0.3) + 2 * (1 - 0.25))
  expect_equal(at(rhs[["B"]]), 2 / 0.5 * (3 * 0.7 - 5 * 0.3))
})

test_that("importSbml keeps a boundary species constant under the reactions it takes part in", {

  if (!.libsbml_works()) skip("libsbml virtualenv not available")
  withr::local_dir(tempdir())
  f <- tempfile(fileext = ".xml")
  writeLines(c(
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">',
    '<model id="bc"><listOfCompartments>',
    '<compartment id="c" size="1" constant="true" spatialDimensions="3"/></listOfCompartments>',
    '<listOfSpecies>',
    '<species id="L" compartment="c" initialAmount="5" hasOnlySubstanceUnits="true" boundaryCondition="true" constant="false"/>',
    '<species id="A" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>',
    '</listOfSpecies>',
    '<listOfParameters><parameter id="k" value="1" constant="true"/></listOfParameters>',
    '<listOfReactions><reaction id="r1" reversible="false">',
    '<listOfReactants><speciesReference species="L" stoichiometry="1" constant="true"/></listOfReactants>',
    '<listOfProducts><speciesReference species="A" stoichiometry="1" constant="true"/></listOfProducts>',
    '<kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci> k </ci><ci> L </ci></apply></math></kineticLaw>',
    '</reaction></listOfReactions></model></sbml>'), f)
  rhs <- as.eqnvec(importSbml(f)$reactions)
  at <- function(e) eval(parse(text = e), list(L = 5, A = 0, k = 1))
  expect_false("L" %in% names(rhs) && at(rhs[["L"]]) != 0)
  expect_equal(at(rhs[["A"]]), 5)
})


test_that("SBML roundtrip preserves symbolic volumes, reaction frames and amounts", {

  if (!.libsbml_works()) skip("libsbml virtualenv not available")
  withr::local_dir(tempdir())

  f <- eqnlist(
    smatrix = matrix(c(-1, -1, 1, NA, NA, -1), nrow = 2, byrow = TRUE,
                     dimnames = list(NULL, c("L", "R", "C"))),
    states = c("L", "R", "C"), rates = c("k_on*L*R", "k_off*C"),
    description = c("bind", "unbind"),
    compartments = list(ext = "V_ext", cyt = "V_cyt"),
    compartmentOf = c(L = "ext", R = "cyt", C = "cyt"),
    reactionCompartment = c("ext", NA),
    amountStates = "C")

  path <- file.path(tempdir(), "roundtrip.xml")
  exportSbml(f, parameters = c(k_on = 1, k_off = 2, V_ext = 5, V_cyt = 3),
             inits = c(L = 1, R = 2, C = 0), filepath = path)
  g <- importSbml(path)$reactions

  expect_equal(unname(g$compartmentOf[c("L", "R", "C")]), c("ext", "cyt", "cyt"))
  expect_equal(g$compartments$ext$volume, "V_ext")
  expect_equal(g$reactionCompartment[1], "ext")
  expect_equal(g$amountStates, "C")

  # The rate strings are not simplified by the roundtrip, so compare numerically.
  pars <- c(k_on = 1, k_off = 2, V_ext = 5, V_cyt = 3, L = 0.7, R = 0.3, C = 0.5)
  value <- function(el) vapply(as.eqnvec(el)[c("L", "R", "C")],
                               function(e) eval(parse(text = e), as.list(pars)), numeric(1))
  expect_equal(value(g), value(f))
})


test_that(".petab_parse_parameters refuses a parameter without estimate", {
  df <- data.frame(parameterId = c("a", "b"), parameterScale = "lin", lowerBound = 0,
                   upperBound = 10, nominalValue = 1, estimate = c(1L, NA),
                   stringsAsFactors = FALSE)
  expect_error(dMod2:::.petab_parse_parameters(df), "estimate")
})


test_that("condition names that collide with a fallback id keep the keys unique", {
  tables <- list(
    conditions = data.frame(conditionId = c("a", "b"), conditionName = c("b", NA),
                            stringsAsFactors = FALSE),
    measurements = data.frame(simulationConditionId = c("a", "b"), stringsAsFactors = FALSE))
  out <- dMod2:::.petab_use_condition_names(tables)
  expect_false(anyDuplicated(out$conditions$conditionId) > 0)
  expect_identical(out$conditions$conditionId, c("a", "b"))
  expect_identical(out$measurements$simulationConditionId, c("a", "b"))
})


test_that("formulas of model files evaluate with the math functions only", {
  expect_equal(dMod2:::.petab_eval_constant("pow(2, 3) + piecewise(1, 2 > 1, 0) + ln(exp(1))"), 10)
  f <- tempfile()
  expect_true(is.na(dMod2:::.petab_eval_constant(sprintf('file.create("%s")', f))))
  expect_false(file.exists(f))
})


test_that("exportSbml writes a root event as two triggers and importSbml joins them again", {
  withr::local_dir(tempdir())
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  reactions <- addReaction(eqnlist(), "A", "B", "k1*A", "fwd", compartment = "compartment")
  events <- eventlist(var = "B", time = NA, value = 0, root = "A - 0.5", method = "replace")
  out_xml <- file.path(tempdir(), "root_export.xml")
  exportSbml(reactions, parameters = c(k1 = 0.8, compartment = 1), inits = c(A = 1, B = 0),
             filepath = out_xml, modelID = "root_export", events = events)
  ev <- importSbml(out_xml)$eventsSource
  expect_equal(nrow(ev), 1L)
  expect_true(grepl("A", ev$root))
})


test_that("importSbml keeps the symbol of a compartment an event resizes", {
  if (!.libsbml_works()) skip("libsbml virtualenv not available")

  f <- tempfile(fileext = ".xml")
  writeLines(c(
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">',
    '<model id="cev"><listOfCompartments>',
    '<compartment id="c" size="1" constant="false" spatialDimensions="3"/></listOfCompartments>',
    '<listOfSpecies><species id="A" compartment="c" initialConcentration="2" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>',
    '<listOfParameters><parameter id="k" value="3" constant="true"/></listOfParameters>',
    '<listOfReactions><reaction id="r1" reversible="false"><listOfReactants>',
    '<speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>',
    '<kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci> k </ci><ci> c </ci><ci> A </ci></apply></math></kineticLaw>',
    '</reaction></listOfReactions>',
    '<listOfEvents><event useValuesFromTriggerTime="true"><trigger initialValue="false" persistent="true">',
    '<math xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time"> time </csymbol><cn> 1 </cn></apply></math></trigger>',
    '<listOfEventAssignments><eventAssignment variable="c"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn> 2 </cn></math></eventAssignment></listOfEventAssignments>',
    '</event></listOfEvents></model></sbml>'), f)
  m <- importSbml(f)
  expect_equal(m$reactions$compartments$c$volume, "c")
  expect_equal(unname(m$compartmentInits["c"]), "1")
})

test_that("preequilibration solves a model whose rate divides by a state", {
  if (!.libsbml_works()) skip("libsbml virtualenv not available")
  out <- file.path(tempdir(), "peqdiv"); dir.create(out, showWarnings = FALSE)
  f <- addReaction(eqnlist(), "", "B", "kb") |> addReaction("B", "", "db*B") |>
    addReaction("", "A", "k*u/B") |> addReaction("A", "", "d*A")
  tr <- list(c1 = eqnvec(A = "0", B = "1", k = "exp(k)", d = "exp(d)", kb = "exp(kb)", db = "exp(db)", u = "1"))
  p <- P(tr, modelname = "peqdiv_p", compile = FALSE, outdir = out)
  data <- datalist(c1 = data.frame(name = "y", time = 1:3, value = exp(-0.5), sigma = 0.1))
  y <- exportPEtab(data, f, c(y = "A"), p, c(k = 0, d = 0, kb = 0.5, db = 0), dir = file.path(out, "pe"),
                   formatVersion = "1", overwrite = TRUE)
  files <- yaml::read_yaml(y)$problems[[1]]
  cf <- file.path(dirname(y), files$condition_files[[1]])
  mf <- file.path(dirname(y), files$measurement_files[[1]])
  ct <- read.delim(cf, colClasses = "character"); pre <- ct; pre$conditionId <- "pre"
  write.table(rbind(ct, pre), cf, sep = "\t", quote = FALSE, row.names = FALSE)
  m <- read.delim(mf, colClasses = "character"); m$preequilibrationConditionId <- "pre"
  write.table(m, mf, sep = "\t", quote = FALSE, row.names = FALSE)
  q <- importPEtab(y, backend = "cppDE", outdir = out, cores = test_cores())
  expect_lt(attr(q$obj(q$bestfit, deriv = FALSE), "chi2"), 1e-12)
})
