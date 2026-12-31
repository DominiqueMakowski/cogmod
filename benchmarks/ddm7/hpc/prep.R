# Build push/ for the cluster: the cell table, the package tree being tested and
# the scripts. Run from the package root:
#
#   Rscript benchmarks/ddm7/hpc/prep.R
#
# One row is one simulated data set and one DDM-7 fit. Truth: sigmandt 0.12 s,
# sigmadrift 0.6, ndt 0.25 s, bias 0.5, and sigmabias 0, 0.3 or 0.6.
#
#   design    what varies                              bias    trials
#   onedrift  nothing                                  free    1000
#   fixbias   4 difficulty levels                      0.5     1000, 4000
#   speedacc  2 difficulty levels x 2 boundaries       free    1000, 4000
#   people    speedacc, for 20 participants x 200      free    4000
#
# The designs come from information.R: what tells sigmabias apart is a bias that
# is pinned down, or a boundary that varies. onedrift is the case known to fail.
here <- "benchmarks/ddm7/hpc"
P <- file.path(here, "push")
unlink(P, recursive = TRUE)
dir.create(file.path(P, "tree"), recursive = TRUE)
one <- function(design, trials) {
  expand.grid(design = design, trials = trials, sigmabias = c(0, 0.3, 0.6), seed = 1:10,
              stringsAsFactors = FALSE)
}
cells <- rbind(one("onedrift", 1000L), one("fixbias", c(1000L, 4000L)),
               one("speedacc", c(1000L, 4000L)), one("people", 4000L))
# in seed order, so that the first half of the array is the whole design with
# half the data sets
cells <- cells[order(cells$seed), ]
utils::write.csv(cells, file.path(P, "cells.csv"), row.names = FALSE)
file.copy(c("DESCRIPTION", "NAMESPACE"), file.path(P, "tree"))
for (d in intersect(c("R", "data", "inst"), list.files())) file.copy(d, file.path(P, "tree"), recursive = TRUE)
invisible(file.copy(file.path(here, c("fit_cell.R", "task.slurm")), P))
cat(nrow(cells), "cells written to", P, "\n")
