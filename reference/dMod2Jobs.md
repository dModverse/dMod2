# Jobs of distributedComputing()

Lists the jobs submitted with
[`distributedComputing()`](https://dmodverse.github.io/dMod2/reference/distributedComputing.md)
that were not deleted with `purge(local = TRUE)`, from every working
directory. The functions of a job are returned by
`distributedComputing(NULL, jobname = , recover = TRUE)`.

## Usage

``` r
dMod2Jobs()
```

## Value

A data frame with one row per job: `jobname`, `on` (the compute
resources), `tasks`, `jobid` (of SLURM), `submitted`, `wd` (the working
directory of the submission) and `local` (whether the local job folder
still exists).

## See also

[`distributedComputing()`](https://dmodverse.github.io/dMod2/reference/distributedComputing.md)

## Examples

``` r
dMod2Jobs()
#> [1] jobname   on        tasks     jobid     submitted wd        local    
#> <0 rows> (or 0-length row.names)
```
