# 11. Remote computing

The conditions of one evaluation are computed in parallel threads,
independent fits and
[profiles](https://dmodverse.github.io/dMod2/articles/methods-profiles.html#def-profile)
in parallel processes.
[`distributedComputing()`](https://dmodverse.github.io/dMod2/reference/distributedComputing.md)
executes R code as tasks in detached processes, locally, over ssh or as
a SLURM array job. Only the local job below is executed at page build.

## Threads and processes

| where | argument | axis |
|----|----|----|
| one evaluation | `options(dMod2.cores = )`, `obj(pars, cores = )` | conditions, threads |
| [`em()`](https://dmodverse.github.io/dMod2/reference/em.md) | `cores` | groups and conditions, threads |
| [`mstrust()`](https://dmodverse.github.io/dMod2/reference/mstrust.md), [`msem()`](https://dmodverse.github.io/dMod2/reference/msem.md) | `cores`, `c(fits = , conditions = )` | fits, processes |
| [`profile()`](https://dmodverse.github.io/dMod2/reference/profile.md) | `cores`, `c(pars = , conditions = )` | parameters, processes |
| [`distributedComputing()`](https://dmodverse.github.io/dMod2/reference/distributedComputing.md) | `tasks`, `on` | tasks, detached processes |

`cores = c(fits = 4, conditions = 2)` runs four fits with two threads
each; the product should remain below the number of cores. A single
condition uses one thread.

``` r

options(dMod2.cores = 2)
fits <- mstrust(obj, mu[free], fixed = gauge, sd = sigma[free], fits = 20,
                cores = c(fits = 4, conditions = 2))
profiles <- profile(obj, best, names(best), fixed = gauge, cores = 8)
```

## Tasks and job code

`distributedComputing(expr, tasks, on)` evaluates `expr` once per task
in a fresh R process; the value is the task result. `tasks` is a count,
a list or vector with one element per task, or a data frame with one row
per task. Inside `expr`:

- `task`: the element or row (as a list, `task$n`), `NULL` when `tasks`
  is a count,
- `taskId`: the position in `tasks`,
- `cores`: the cores of the task, e.g. for `mstrust(cores = cores)`.

`input` names the session objects required by the code, by default all
objects of the calling environment. dMod2 is attached in the process;
session options are not transferred.

The following example computes the coverage of the 95% t interval for
exponential samples, with one task per sample size:

``` r

interval <- function(y) t.test(y)$conf.int
sizes <- data.frame(n = c(5, 10, 20, 50))
job <- distributedComputing(
  {
    message("task ", taskId, ": samples of size ", task$n)
    covered <- replicate(2000, {
      ci <- interval(rexp(task$n))
      ci[1] < 1 && 1 < ci[2]
    })
    data.frame(n = task$n, coverage = mean(covered))
  },
  tasks = sizes, on = localNode(cores = 1), jobname = "coverage", input = "interval", seed = 1
)
#> coverage: 4 tasks started on localhost (1 core)
job
#> Job coverage: 4 tasks on localhost (1 core)
#> check(), wait(), get(combine = TRUE, all = FALSE), log(i), purge(local = FALSE), terminate()
```

The call returns once the tasks have started. `job` is a list of
functions:

``` r

job$check()
#> coverage: 0 of 4 tasks done, 4 running
job$wait(interval = 1)
#> coverage: 0 of 4 tasks done, 4 running
#> coverage: 1 of 4 tasks done, 3 running
#> coverage: 2 of 4 tasks done, 2 running
#> coverage: 3 of 4 tasks done, 1 running
#> coverage: 4 of 4 tasks done
job$get()
#>    n coverage
#> 1  5   0.8760
#> 2 10   0.8960
#> 3 20   0.9285
#> 4 50   0.9445
```

Task `i` uses the seed `seed + i`. A task that fails returns the
`try-error`; the other tasks continue.

| function | does |
|----|----|
| `check()` | reports the number of completed, running and failed tasks; `TRUE` once no task is running |
| `wait()` | polls until no task is running |
| [`get()`](https://rdrr.io/r/base/get.html) | returns the results: parlists joined by [`c()`](https://rdrr.io/r/base/c.html), data frames by [`rbind()`](https://rdrr.io/r/base/cbind.html), others as a list; `combine = FALSE` one entry per task |
| `log(i)` | last output lines of task `i` |
| `terminate()` | stops the tasks |
| `purge(local = TRUE)` | deletes the job on the nodes and on the local machine |

``` r

job$log(2)
#> task 2: samples of size 10
job$purge(local = TRUE)
```

With `wait = TRUE`,
[`distributedComputing()`](https://dmodverse.github.io/dMod2/reference/distributedComputing.md)
waits for completion, returns the results and deletes the job. The code
is executed in the job folder `<jobname>_folder/<k>` of node `k`, in the
working directory for the local machine and in the home directory of a
remote node; `get(all = TRUE)` copies the files written there back to
the local machine.

## Nodes and workers

`on` specifies where the tasks are executed:

``` r

on <- localNode()                                        # the local machine
on <- sshNodes(c("server1", "server2"), cores = 10)
on <- sshNodes(cores = c(server1 = 24, server2 = 20))
on <- slurmCluster("mycluster", cores = 8, walltime = "12:00:00")
```

A node is an ssh destination (`"host"`, `"user@host"`) with key
authentication, or `"localhost"`. Each node is one worker. The tasks are
assigned to the workers in turn, and a worker processes the assigned
tasks sequentially with the `cores` of the node, by default the free
cores reported by
[`detectFreeCores()`](https://dmodverse.github.io/dMod2/reference/detectFreeCores.md).
The default `tasks = NULL` creates one task per worker. The tasks
continue after the end of the ssh connection and of the session.

## Model files and builds

The model files of a job are those of the model objects in `input`.
`build` specifies how they are provided on the nodes:

| `build` | on the node |
|----|----|
| `"compile"` | sources compiled against the cppDE installed there |
| `"link"` | object files copied and linked, requires a compatible compiler |
| `"copy"` | shared objects copied, requires a compatible node |
| `"auto"` (default) | `"copy"` on the local machine, otherwise `"compile"` |

The build is executed once per node, on SLURM once on the login node. A
failed build aborts the submission and prints the end of the build log.
`libs` prepends library paths on the nodes.

## Recovery

A job persists beyond the session.
[`dMod2Jobs()`](https://dmodverse.github.io/dMod2/reference/dMod2Jobs.md)
lists the registered jobs, and `recover = TRUE` with a job name returns
the job functions without resubmitting. With `on`, a job submitted from
another machine is also located on the remote nodes:

``` r

dMod2Jobs()
job <- distributedComputing(jobname = "fits", recover = TRUE)
job <- distributedComputing(jobname = "fits", on = sshNodes(c("server1", "server2")),
                            recover = TRUE)
```

## SLURM clusters

[`slurmCluster()`](https://dmodverse.github.io/dMod2/reference/localNode.md)
specifies the login node and the resources per array task: `cores`,
`walltime`, `memPerCore` in GB. By default every task is one array task.
The job folder lies in the home directory of the login node, which must
be accessible from the compute nodes.

[`slurmTemplate()`](https://dmodverse.github.io/dMod2/reference/slurmTemplate.md)
configures the job script once per login node. A template is a job
script with placeholders `{{ }}` for the resources and one line
`{{ run }}`; the lines before `{{ run }}` set up the environment, also
for the build. The shipped template for the bwForCluster Helix:

``` r

writeLines(readLines(system.file("slurm", "helix.sh", package = "dMod2")))
#> #!/bin/bash
#> # Job script template of distributedComputing() on slurmCluster("helix", ...) for
#> # the bwForCluster Helix, set up with slurmTemplate("helix"). The {{ ... }} fields
#> # are filled in, {{ run }} runs the tasks of one array task.
#> #SBATCH --job-name={{ jobname }}
#> #SBATCH --array=1-{{ ntasks }}
#> #SBATCH --partition=cpu-single
#> #SBATCH --nodes=1
#> #SBATCH --ntasks-per-node={{ cores }}
#> #SBATCH --mem-per-cpu={{ memPerCore }}gb
#> #SBATCH --time={{ walltime }}
#> #SBATCH --output=slurm_%A_%a.out
#> 
#> module load compiler/gnu/13.3
#> module load math/R
#> 
#> {{ run }}
```

``` r

slurmTemplate("mycluster", from = "~/mycluster.sh")   # once, from a job script, for editing
slurmTemplate("helix")                                 # the template dMod2 ships for Helix
cluster <- slurmCluster("helix", cores = 1, walltime = "12:00:00")
```

## Fits and profiles of the guide project

The 200 fits of
[Optimization](https://dmodverse.github.io/dMod2/articles/guide-optimization.md)
are submitted as 200 tasks with one fit each:

``` r

free <- setdiff(names(mu), names(gauge))
fitsJob <- distributedComputing(
  mstrust(obj, mu[free], fixed = gauge, sd = sigma[free], fits = 1, iterlim = 1000, tolControl = tolerances),
  tasks = 200, on = cluster, jobname = "oppelt_fits", seed = 1,
  input = c("obj", "mu", "sigma", "free", "gauge", "tolerances"))
fitsJob$check()
fitsJob$wait(interval = 60)
fits <- as.parframe(fitsJob$get())
fitsJob$purge(local = TRUE)
```

The profiles of [Profile
likelihood](https://dmodverse.github.io/dMod2/articles/guide-profiles.md)
are computed with one side of one parameter per task;
[`get()`](https://rdrr.io/r/base/get.html) combines both sides into one
profile:

``` r

sides <- expand.grid(par = names(best), side = c("left", "right"), stringsAsFactors = FALSE)
profilesJob <- distributedComputing(
  profile(obj, best, task$par, side = task$side, fixed = gauge,
          limits = c(lower = -7, upper = 7), stepControl = list(stop = "data"),
          optControl = list(iterlim = 100, tolControl = tolerances)),
  tasks = sides, on = cluster, jobname = "oppelt_profiles",
  input = c("obj", "best", "gauge", "tolerances"))
profilesJob$wait(interval = 60)
profiles <- profilesJob$get()
```

An [`msem()`](https://dmodverse.github.io/dMod2/reference/msem.md)
multistart is divided by `which`: every task draws all starts from the
same seed and fits only those specified in `which`. The 200 starts of
[Sparse
deviations](https://dmodverse.github.io/dMod2/articles/guide-sparse-deviations.md):

``` r

dcfJob <- distributedComputing({
  set.seed(3)
  msem(objSS, randomSS, c(initDCF, prob_compound = 0.2, tau_compound = 0.5),
       fixed = gaugeReduced, fits = 200, sd = 0.5, keepFits = TRUE, which = task)
}, tasks = as.list(1:200), on = cluster, jobname = "oppelt_dcf",
input = c("objSS", "randomSS", "initDCF", "gaugeReduced"))
fitDCF <- dcfJob$get()
```

[`get()`](https://rdrr.io/r/base/get.html) returns the best
[`msem()`](https://dmodverse.github.io/dMod2/reference/msem.md) fit
together with all starts. Over ssh, one task is created per node:

``` r

fitsJob <- distributedComputing(
  mstrust(obj, mu[free], fixed = gauge, sd = sigma[free], fits = 10 * cores, iterlim = 1000,
          tolControl = tolerances, cores = cores),
  on = sshNodes(c("server1", "server2")), jobname = "oppelt_fits", seed = 1,
  input = c("obj", "mu", "sigma", "free", "gauge", "tolerances"))
```

[Bile acid
transport](https://github.com/dModverse/dMod2/tree/master/examples/bileAcidTransport)
computes the multistarts as a local job, [Kok
2020](https://github.com/dModverse/dMod2/tree/master/examples/kokMSB2020)
the 200 fits as a SLURM array job.

## System requirements

- A POSIX shell locally (on Windows the `sh` of Rtools) and on every
  remote node, bash on remote nodes for `build = "compile"` (default)
  and `"link"`.
- Remote nodes: ssh with key authentication, dMod2 and cppDE for the R
  on the node `PATH` or in `libs`, a compiler for `build = "compile"`.
- `zstd` on every remote node if the local machine has it.

Reference:
[`distributedComputing()`](https://dmodverse.github.io/dMod2/reference/distributedComputing.md),
[`localNode()`](https://dmodverse.github.io/dMod2/reference/localNode.md),
[`sshNodes()`](https://dmodverse.github.io/dMod2/reference/localNode.md),
[`slurmCluster()`](https://dmodverse.github.io/dMod2/reference/localNode.md),
[`slurmTemplate()`](https://dmodverse.github.io/dMod2/reference/slurmTemplate.md),
[`detectFreeCores()`](https://dmodverse.github.io/dMod2/reference/detectFreeCores.md),
[`dMod2Jobs()`](https://dmodverse.github.io/dMod2/reference/dMod2Jobs.md),
[`mstrust()`](https://dmodverse.github.io/dMod2/reference/mstrust.md),
[`msem()`](https://dmodverse.github.io/dMod2/reference/msem.md),
[`profile()`](https://dmodverse.github.io/dMod2/reference/profile.md)

[← 10. PEtab import and
export](https://dmodverse.github.io/dMod2/articles/guide-petab.md)
