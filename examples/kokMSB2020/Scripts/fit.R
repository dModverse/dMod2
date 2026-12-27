# Multistart of 200 fits around the published optimum on the bwForCluster Helix. Saves
# Results/fits.rds, which check.R and plots.R read.

if (!exists("obj")) source("Models/model.R")

# The fits run through distributedComputing() as a SLURM array job of 10 tasks.
# slurmCluster("helix", cores = 20) names the login node and the 20 cores of each array task; in
# the task `cores` holds them, and mstrust() runs 20 fits on them, with a separate seed per task.
# The sources of the objective are compiled once on the login node, and the job script is the
# one dMod2 ships for Helix, set up once with slurmTemplate("helix"). A single fit takes about an
# hour on one core.
# The authors acknowledge support by the state of Baden-Wuerttemberg through bwHPC and the
# German Research Foundation (DFG) through grant INST 35/1597-1 FUGG.
#
# The job needs an account on Helix, reached by ssh with a key under the host alias `helix` of
# ~/.ssh/config, with dMod2 and cppDE installed there. A job folder kok_mstrust_folder/ in the
# project means the job was submitted from here already: the call then recovers the job
# functions instead of submitting again.
slurmTemplate("helix", edit = FALSE)
job <- distributedComputing(
  mstrust(obj, bestfit, fits = 20, cores = cores, sd = 4, iterlim = 1e4L,
          tolControl = list(ftol = 1e-5, mtol = 1e-5, gtol = 1e-2)),
  tasks = 10, on = slurmCluster("helix", cores = 20, walltime = "24:00:00"),
  jobname = "kok_mstrust", seed = 1L, input = c("obj", "bestfit"),
  recover = dir.exists("kok_mstrust_folder")
)

# check() is TRUE once no task runs; get() joins the parlists of the tasks
job$check()
fits <- as.parframe(job$get())
saveRDS(fits, "Results/fits.rds")
