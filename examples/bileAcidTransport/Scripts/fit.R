# Multistarts of the free and the steady-state start, run as tasks through distributedComputing(),
# and the fit with fixed reflux. Saves Results/fits.rds, which profiles.R, prediction.R and
# plots.R read.

if (!exists("obj")) source("Models/model.R")


# Free start ----
# distributedComputing() saves the objects named in `input`, copies them with the code and the
# shared objects of the model to the job folder ba_fits_folder/ and runs the code there in the
# background, as one task on the local machine. In the task, `cores` holds the cores of `on`.
# ?distributedComputing shows how to send the same code to other machines with sshNodes() or to
# a SLURM cluster with slurmCluster().
job <- distributedComputing(
  mstrust(obj, pouter, sd = 4, fits = 50, cores = cores),
  on = localNode(cores), jobname = "ba_fits", input = c("obj", "pouter"), seed = 1
)
job

# wait() reports the tasks done, running or failed until none runs. get() joins the parlists of
# the tasks; purge() deletes the job folders.
job$wait(interval = 5)
fits <- as.parframe(job$get())
job$purge(local = TRUE)
plotValues(fits, pseudoLog = TRUE)


# Steady-state start ----
# `wait = TRUE` waits for the tasks, returns their results and deletes the job.
fitsSS <- distributedComputing(
  mstrust(objSS, pouterSS, sd = 4, fits = 50, cores = cores),
  on = localNode(cores), jobname = "ba_fits_ss", input = c("objSS", "pouterSS"),
  seed = 2, wait = TRUE
) |>
  as.parframe()
plotValues(fitsSS, pseudoLog = TRUE)


# Fixed reflux ----
# one fit from the best steady-state fit, without the parameter of the open reflux
fitFixed <- trust(objFixed, as.parvec(fitsSS)[getParameters(pFixed)], rinit = 1)
fitFixed$value
fitFixed$converged


# Save ----
dir.create("Results", showWarnings = FALSE)
saveRDS(list(free = fits, steadyState = fitsSS, fixed = fitFixed$argument),
        "Results/fits.rds")
