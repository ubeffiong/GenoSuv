#!/usr/bin/env Rscript
# TransPhylo transmission-tree inference from a DATED phylogeny (e.g. TreeTime's timetree, branch lengths in YEARS).
#
#   Rscript transphylo_run.R --tree dated.nwk --last-sample 2024.85 --out prefix \
#       --gen-shape 4 --gen-scale 0.0068 --samp-shape 4 --samp-scale 0.0082 --iter 5000 --burnin 0.5 --seed 1
#
# Writes  <out>_links.tsv    infector, infectee, probability  (infector "unsampled" = a host that was not sequenced)
#         <out>_hosts.tsv    per sampled host: probability the infector is unsampled
#         <out>_params.tsv   posterior of R (off.r), sampling proportion (pi), and the MCMC settings
#
# HONESTY: the generation-time (gen-*) and sampling-time (samp-*) Gamma parameters are INPUTS from the user's own epidemiology.
# Lassa virus infections are mostly rodent-to-human spillover; this model assumes person-to-person chains, so its output is a
# hypothesis, not a finding. Both are said again in TRANSMISSION_CAVEATS.txt, which is written with every result.

suppressPackageStartupMessages({
  if (!requireNamespace("TransPhylo", quietly = TRUE)) stop("R package 'TransPhylo' is not installed")
  if (!requireNamespace("ape", quietly = TRUE)) stop("R package 'ape' is not installed")
})

args <- commandArgs(trailingOnly = TRUE)
opt <- list(iter = 5000, burnin = 0.5, seed = 1, `gen-shape` = 4, `gen-scale` = 0.0068, `samp-shape` = 4, `samp-scale` = 0.0082,
            `date-t` = NA, `update-pi` = "1")
i <- 1
while (i <= length(args)) {
  key <- sub("^--", "", args[i])
  if (i == length(args)) stop(paste("missing value for", args[i]))
  opt[[key]] <- args[i + 1]
  i <- i + 2
}
need <- c("tree", "last-sample", "out")
for (k in need) if (is.null(opt[[k]])) stop(paste("missing --", k, sep = ""))
num <- function(k) as.numeric(opt[[k]])

set.seed(as.integer(opt$seed))
tr <- ape::read.tree(opt$tree)
if (is.null(tr)) stop("could not read the tree")
if (ape::Ntip(tr) < 3) stop("the tree has fewer than 3 tips")
tr <- ape::multi2di(tr)                      # TransPhylo needs a binary tree
tr$edge.length[tr$edge.length < 1e-8] <- 1e-8
last <- num("last-sample")
ptree <- TransPhylo::ptreeFromPhylo(tr, dateLastSample = last)

date_t <- if (is.na(opt$`date-t`)) Inf else num("date-t")      # end of the observation period; Inf = observation ended at the last sample
res <- TransPhylo::inferTTree(ptree, mcmcIterations = as.integer(opt$iter), thinning = max(1L, as.integer(opt$iter) %/% 1000L),
                              w.shape = num("gen-shape"), w.scale = num("gen-scale"),
                              ws.shape = num("samp-shape"), ws.scale = num("samp-scale"),
                              dateT = date_t, updatePi = (opt$`update-pi` == "1"), verbose = FALSE)

n <- length(res)
keep <- seq.int(max(1L, ceiling(n * num("burnin"))), n)
post <- res[keep]

# --- who infected whom: posterior probability of each infector -> infectee pair, plus "unsampled"
labs <- ptree$nam
if (is.null(labs)) labs <- tr$tip.label
mat <- TransPhylo::computeMatWIW(post, burnin = 0)         # rows infector, columns infectee (sampled hosts only)
mat <- as.matrix(mat)
if (is.null(rownames(mat))) { rownames(mat) <- labs; colnames(mat) <- labs }
rows <- list()
hosts <- list()
for (j in seq_len(ncol(mat))) {
  colj <- mat[, j]
  uns <- max(0, 1 - sum(colj))
  hosts[[length(hosts) + 1]] <- data.frame(host = colnames(mat)[j], p_infector_unsampled = round(uns, 4), stringsAsFactors = FALSE)
  for (i2 in which(colj > 0)) {
    rows[[length(rows) + 1]] <- data.frame(infector = rownames(mat)[i2], infectee = colnames(mat)[j], probability = round(colj[i2], 4), stringsAsFactors = FALSE)
  }
  rows[[length(rows) + 1]] <- data.frame(infector = "unsampled", infectee = colnames(mat)[j], probability = round(uns, 4), stringsAsFactors = FALSE)
}
links <- do.call(rbind, rows)
links <- links[order(links$infectee, -links$probability), ]
write.table(links, paste0(opt$out, "_links.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, hosts), paste0(opt$out, "_hosts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- reproduction number and sampling proportion (posterior over the retained samples)
getp <- function(name) vapply(post, function(r) as.numeric(r[[name]]), numeric(1))
summ <- function(x) c(mean = mean(x), lower = unname(quantile(x, 0.025)), upper = unname(quantile(x, 0.975)))
ro <- summ(getp("off.r")); pi <- summ(getp("pi"))
out <- data.frame(parameter = c("R (mean offspring, off.r)", "sampling proportion (pi)", "mcmc_iterations_recorded", "after_burnin"),
                  mean = c(ro["mean"], pi["mean"], n, length(post)),
                  lower95 = c(ro["lower"], pi["lower"], NA, NA), upper95 = c(ro["upper"], pi["upper"], NA, NA))
write.table(out, paste0(opt$out, "_params.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("TransPhylo finished: ", length(post), " posterior samples, ", nrow(links), " links\n", sep = "")
