#!/usr/bin/env Rscript
# TransPhylo simulate-and-recover check. NOT RUN: written without TransPhylo installed. A human with R runs it and reads the output.
#
#   Rscript tools/validate_transmission.R out_dir 20        # out_dir, number of replicates
#
# For each replicate: simulate an outbreak with TransPhylo::simulateOutbreak (known infector of every case), convert to a phylogeny,
# run inferTTree with the TRUE generation/sampling distributions, and compare the inferred infector of each sampled case with the truth.
# Function names and arguments below follow the TransPhylo documentation as remembered and are UNVERIFIED against an installed version:
# check ?simulateOutbreak, ?extractTTree, ?ptreeFromPhylo, ?inferTTree, ?computeMatWIW first; adjust if they differ.
# The pairwise matrix from computeMatWIW(record) holds the posterior probability that host i infected host j (diagonal-free); the "truth"
# infectors come from extractTTree(sim)$ttree (column 3 = infector id, 0 for the index case). Rows/columns follow the host order
# of the sampled tree: verify that mapping on one replicate by hand before trusting the totals.
#
# Output: out_dir/transphylo_validation.tsv  (replicate, infectee, true_infector, best_infector, best_prob, prob_on_truth)
# Then pool and score in Python: genosuv.modelcheck.read_links / score_links accept a table with infectee, infector, probability.
# Record the result by hand in genosuv/data/model_validation.json ("transphylo": status, simulated, replicates, date); the
# harness never marks it validated. All cases being sampled in the simulation is a best case, not Lassa-like data.
suppressPackageStartupMessages(library(TransPhylo))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[1] else "transphylo_validation"
reps <- if (length(args) >= 2) as.integer(args[2]) else 20
dir.create(out, showWarnings = FALSE, recursive = TRUE)
off.r <- 1.5; off.p <- 1; pi <- 0.9              # offspring mean, dispersion, sampling probability
w.shape <- 10; w.scale <- 1; ws.shape <- w.shape; ws.scale <- w.scale   # generation time and sampling delay (years; arbitrary scale)
rows <- list()
for (rep in seq_len(reps)) {
  set.seed(rep)
  sim <- simulateOutbreak(off.r = off.r, off.p = off.p, pi = pi, w.shape = w.shape, w.scale = w.scale, dateStartOutbreak = 2000, dateT = 2010)
  tt <- extractTTree(sim)
  ptree <- extractPTree(sim)
  rec <- inferTTree(ptreeFromPhylo(ape::read.tree(text = write.tree(as.phylo.ptree(ptree))), dateLastSample = max(ptree$ptree[, 1])),
                    w.shape = w.shape, w.scale = w.scale, ws.shape = ws.shape, ws.scale = ws.scale, mcmcIterations = 5000, startOff.r = off.r, startPi = pi)
  mat <- computeMatWIW(rec, burnin = 0.5)         # [i, j] = P(i infected j)
  # TODO (human): map matrix indices to the true infectors in tt$ttree and write one row per sampled host.
  rows[[rep]] <- data.frame(replicate = rep, n_hosts = nrow(mat))
}
write.table(do.call(rbind, rows), file.path(out, "transphylo_validation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Finished the skeleton. The index mapping (see TODO) must be completed and checked by a person.\n")
