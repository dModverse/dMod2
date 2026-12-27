# Job script templates of SLURM clusters

Sets up the job script template of a SLURM cluster, once per login node.
The templates are stored in `tools::R_user_dir("dMod2", "config")` and
persist across sessions;
[`distributedComputing()`](https://dmodverse.github.io/dMod2/reference/distributedComputing.md)
on a
[`slurmCluster()`](https://dmodverse.github.io/dMod2/reference/localNode.md)
uses the template named like the login node of the cluster.

## Usage

``` r
slurmTemplate(
  login = NULL,
  from = login,
  edit = interactive(),
  overwrite = FALSE
)
```

## Arguments

- login:

  The login node, as in
  [`slurmCluster()`](https://dmodverse.github.io/dMod2/reference/localNode.md).
  `NULL` (default) lists the existing templates.

- from:

  The initial template: the name of a template included in dMod2, such
  as `"helix"`, or the path of a job script. Defaults to the included
  template named `login`.

- edit:

  Logical, opens the template in the editor. Default
  [`interactive()`](https://rdrr.io/r/base/interactive.html).

- overwrite:

  Logical. `TRUE` replaces an existing template; with `FALSE` (default)
  it is preserved.

## Value

The path of the template, invisibly. Without `login` the paths of the
existing templates, named by login node.

## Details

A template is a job script with the placeholders `{{ jobname }}`,
`{{ ntasks }}` (the number of array tasks), `{{ cores }}`,
`{{ memPerCore }}`, `{{ walltime }}` and one line `{{ run }}`, which
runs the tasks of the array task `SLURM_ARRAY_TASK_ID`. The lines before
`{{ run }}` that are not comments set up the environment, for example
with `module load`; the build on the login node uses the same
environment. A job script of the cluster is converted to a template by
inserting these placeholders. A template for the bwForCluster Helix,
`"helix"`, is included in dMod2.

## See also

[`distributedComputing()`](https://dmodverse.github.io/dMod2/reference/distributedComputing.md),
[`slurmCluster()`](https://dmodverse.github.io/dMod2/reference/localNode.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# once per login node, from a job script of the cluster
slurmTemplate("mycluster", from = "~/mycluster.sh")
# the template dMod2 ships for the bwForCluster Helix
slurmTemplate("helix")
slurmTemplate()
} # }
```
