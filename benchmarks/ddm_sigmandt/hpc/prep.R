# Build push/ for the cluster: the article's data, the cell table, the package
# tree being tested and the scripts. Run from the package root:
#
#   Rscript benchmarks/ddm_sigmandt/hpc/prep.R
#
# "article": the decision-making article's DDM on its own data, 4 seeds of
# each of three models. "recover": 20 simulated data sets per cell, 20
# participants x 200 trials, true sigmandt 0.05 or 0.15 s, true sigmadrift 0 or
# 0.8, all fitted with both free. The 2026-12-30 run stopped at 10 data sets per
# cell (rows 1-52, `run.sh submit 1-52`): a fit took hours, not one.
here <- "benchmarks/ddm_sigmandt/hpc"
P <- file.path(here, "push")
unlink(P, recursive = TRUE)
dir.create(file.path(P, "tree"), recursive = TRUE)
dm <- as.data.frame(readRDS("vignettes/models/m_ddm.rds")$data)[, c("RT", "Error", "Condition")]
saveRDS(dm, file.path(P, "dm.rds"), version = 2)
cells <- rbind(
  data.frame(what = "article", expand.grid(seed = 1:4, model = c("ddm5_st0", "ddm5", "ddm4"), stringsAsFactors = FALSE), sigmandt = NA, sigmadrift = NA),
  data.frame(what = "recover", expand.grid(seed = 1:20, model = "ddm5_st0", sigmandt = c(0.05, 0.15), sigmadrift = c(0, 0.8), stringsAsFactors = FALSE)))
# the recovery cells in seed order, so that a stopped array leaves every cell
# of the design equally filled
cells <- cells[order(cells$what, ifelse(cells$what == "article", 0, cells$seed)), ]
utils::write.csv(cells, file.path(P, "cells.csv"), row.names = FALSE)
file.copy(c("DESCRIPTION", "NAMESPACE"), file.path(P, "tree"))
for (d in c("R", "data", "inst")) file.copy(d, file.path(P, "tree"), recursive = TRUE)
invisible(file.copy(file.path(here, c("fit_cell.R", "task.slurm")), P))
cat(nrow(cells), "cells written to", P, "\n")
