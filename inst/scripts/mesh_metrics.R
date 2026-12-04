args <- commandArgs(TRUE)
if (!length(args)) stop("usage: Rscript mesh_metrics.R folder_or_mesh [out.csv] [specimens.csv]")
suppressMessages(library(sigaltMesh3d))
print(mesh_batch(args[1], if (length(args) > 1) args[2] else "mesh_metrics.csv", if (length(args) > 2) args[3] else NULL))
