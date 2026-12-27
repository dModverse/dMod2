# Installation and troubleshooting

dMod2 compiles C++ code for every model during the R session. This
requires a C++17 compiler and Python with SymPy for code generation.
Some features require further Python packages.

## Package installation

``` r

remotes::install_github("dModverse/dMod2")
```

[cppDE](https://dmodverse.github.io/cppDE/) and
[cOde](https://github.com/dkaschek/cOde) are listed under `Remotes:` and
installed together with dMod2. Models are compiled against the installed
cppDE headers, so cppDE is installed first; after a cppDE reinstall, the
next
[`compile()`](https://dmodverse.github.io/dMod2/reference/compile.md)
recompiles the model sources.

## C++ compiler

| system | what to install |
|----|----|
| Linux | compilers R was built with, e.g. `sudo apt install r-base-dev` |
| macOS | Xcode command line tools, `xcode-select --install` |
| Windows | [Rtools](https://cran.r-project.org/bin/windows/Rtools/) matching the R version |

[`compile()`](https://dmodverse.github.io/dMod2/reference/compile.md)
calls `R CMD SHLIB` with the compiler and flags of R, `~/.R/Makevars`
included. `pkgbuild::check_build_tools(debug = TRUE)` tests whether a
compiler is available to R.

## Python environment

cppDE and dMod2 declare their Python packages with
[`reticulate::py_require()`](https://rstudio.github.io/reticulate/reference/py_require.html);
[reticulate](https://rstudio.github.io/reticulate/) provides a Python
environment with these packages on first use.

| package | needed for |
|----|----|
| `sympy` | code generation, symbolic derivatives, [`steadyStates()`](https://dmodverse.github.io/dMod2/reference/steadyStates.md) |
| `numpy`, `scipy` | symbolic layer of dMod2 |
| `python-libsbml` | [`importSbml()`](https://dmodverse.github.io/dMod2/reference/importSbml.md), [`exportSbml()`](https://dmodverse.github.io/dMod2/reference/exportSbml.md), [`importPEtab()`](https://dmodverse.github.io/dMod2/reference/importPEtab.md), [`exportPEtab()`](https://dmodverse.github.io/dMod2/reference/exportPEtab.md) |
| `symident` | [`symmetryDetection()`](https://dmodverse.github.io/dMod2/reference/symmetryDetection.md), [`symmetryReduction()`](https://dmodverse.github.io/dMod2/reference/symmetryReduction.md) |

These functions also require R packages that are only suggested by dMod2
and are therefore not installed by `install_github()`: `rjson` for SBML,
`yaml` for PEtab and `jsonlite` for the symmetries.

With `RETICULATE_PYTHON` set, reticulate uses the specified Python and
does not provision an environment. A missing symident or python-libsbml
is installed into it by dMod2 with
[`reticulate::py_install()`](https://rstudio.github.io/reticulate/reference/py_install.html).
The packages can also be installed beforehand:

``` sh
python -m pip install sympy numpy scipy python-libsbml symident
```

[`reticulate::py_config()`](https://rstudio.github.io/reticulate/reference/py_config.html)
reports the Python of the session. The SBML and PEtab interfaces run
libsbml in a separate Python process, whose interpreter is specified by
`DMOD_LIBSBML_PYTHON`.

## symident and msolve

On first use of
[`symmetryDetection()`](https://dmodverse.github.io/dMod2/reference/symmetryDetection.md)
or
[`symmetryReduction()`](https://dmodverse.github.io/dMod2/reference/symmetryReduction.md),
dMod2 installs [symident](https://dmodverse.github.io/symident/) from
PyPI into the session Python. If the installation fails, the error
message states the interpreter; `pip install -U symident` with that
interpreter installs the package.

Coupled steady states in a steady-state start require
[msolve](https://msolve.lip6.fr/). Interactively,
[`symmetryDetection()`](https://dmodverse.github.io/dMod2/reference/symmetryDetection.md)
offers to build it into the symident cache, on Windows with Rtools.
`SYMIDENT_MSOLVE` specifies the path of an existing msolve build:

``` r

Sys.setenv(SYMIDENT_MSOLVE = "/opt/msolve/bin/msolve")
```

Every environment variable `SYMIDENT_<NAME>` is passed to symident as
the switch `<name>`, see Details of
[`?symmetryDetection`](https://dmodverse.github.io/dMod2/reference/symmetryDetection.md).

## Optional solver libraries

The default backend requires no further libraries.
`odemodel(backend = "Sundials")` requires SUNDIALS, and a sparse
Jacobian requires SuiteSparse/KLU; cppDE detects both at install time.
Without administrator rights,

``` r

cppDE::installLibs("sundials")      # or "suitesparse"
```

builds them in a user cache; cppDE is subsequently reinstalled with the
printed command.

## Output directory

The constructors
([`odemodel()`](https://dmodverse.github.io/dMod2/reference/odemodel.md),
[`Y()`](https://dmodverse.github.io/dMod2/reference/Y.md),
[`P()`](https://dmodverse.github.io/dMod2/reference/P.md), …) write C++
sources into `getOption("dMod2.outdir")`, by default the working
directory;
[`compile()`](https://dmodverse.github.io/dMod2/reference/compile.md)
writes the object files and the shared object to the same directory and
skips unchanged sources. `odemodel(backend = "deSolve")` compiles in the
working directory only. For temporary files:

``` r

options(dMod2.outdir = tempdir())
```

## Common errors

**`Compilation failed: ...` with “command not found” or `make`
missing.** No compiler is available: Rtools is missing or does not match
the R version (Windows), or the command line tools are missing (macOS).
`pkgbuild::check_build_tools(debug = TRUE)` reports the steps of the
compiler check.

**`Compilation failed: ...` with C++ errors in generated code.** The
compiler does not support C++17. Update the compiler, on Windows by
updating Rtools.

**Python or SymPy errors when building the model.** Python is not
available or does not provide SymPy. Check
[`reticulate::py_config()`](https://rstudio.github.io/reticulate/reference/py_config.html);
with `RETICULATE_PYTHON` set, install SymPy there.

**`Could not provision a Python with python-libsbml`.** Install
`python-libsbml` into the session Python, or set `DMOD_LIBSBML_PYTHON`
to an interpreter that provides the package.

**`... source files would need as many shared objects, but R can load at most ...`.**
Pass `output = "<name>"` to
[`compile()`](https://dmodverse.github.io/dMod2/reference/compile.md) to
link all sources into one shared object.

**`A shared library named '...' is already loaded`.** A model name was
used twice; dMod2 appends `_2`, `_3`, … A new name avoids the warning.

**`A sparse Jacobian was requested, but cppDE was installed without the KLU linear solver`.**
Run `cppDE::installLibs("suitesparse")` and reinstall cppDE.

**`NULL value passed as symbol address`.** A model shared object was
unloaded by [`dyn.unload()`](https://rdrr.io/r/base/dynload.html).
Restart R;
[`loadDLL()`](https://dmodverse.github.io/dMod2/reference/loadDLL.md)
loads without unloading.

**[`mstrust()`](https://dmodverse.github.io/dMod2/reference/mstrust.md)
or [`profile()`](https://dmodverse.github.io/dMod2/reference/profile.md)
with `cores > 1` hangs.** A threaded BLAS without thread control
([`cppDE::blasThreads()`](https://dmodverse.github.io/cppDE/reference/blasThreads.html)
returns `NA`) deadlocks in forked workers. Start R with
`OMP_NUM_THREADS=1`.
