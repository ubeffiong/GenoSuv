#!/usr/bin/env Rscript
# outbreaker2 transmission-tree inference from an ALIGNMENT + collection dates (no dated tree needed).
#
#   Rscript outbreaker2_run.R --aln tips.fasta --dates dates.tsv --out prefix --gen-mean 10 --gen-sd 5 \
#       --inc-mean 12 --inc-sd 6 --iter 20000 --sample-every 20 --burnin 0.2 --seed 1
#
# dates.tsv: sample_id<TAB>day  (integer days from the earliest sample). All times in DAYS.
# gen-*: generation-time distribution (infector's infection -> infectee's infection), inc-*: delay from infection to the collection date
# (outbreaker2's f_dens). BOTH ARE USER INPUTS; the defaults used by GenoSuv are placeholders, not Lassa estimates.
#
# Writes  <out>_links.tsv   infector, infectee, probability (support), mean generation time; "unsampled" is not modelled by
#                            outbreaker2's basic model, so a case whose best ancestor has low support is simply low-support
#         <out>_params.tsv   mutation rate (no reproduction number: see the note near the end)
# Lassa virus: mostly rodent-to-human spillover. This model assumes person-to-person chains: output is hypothesis-generating only.

suppressPackageStartupMessages({
  for (p in c("outbreaker2", "ape")) if (!requireNamespace(p, quietly = TRUE)) stop(paste0("R package '", p, "' is not installed"))
})
args <- commandArgs(trailingOnly = TRUE)
opt <- list(iter = 20000, `sample-every` = 20, burnin = 0.2, seed = 1, `gen-mean` = 10, `gen-sd` = 5, `inc-mean` = 12, `inc-sd` = 6)
i <- 1
while (i <= length(args)) {
  key <- sub("^--", "", args[i])
  if (i == length(args)) stop(paste("missing value for", args[i]))
  opt[[key]] <- args[i + 1]
  i <- i + 2
}
for (k in c("aln", "dates", "out")) if (is.null(opt[[k]])) stop(paste("missing --", k, sep = ""))
num <- function(k) as.numeric(opt[[k]])
set.seed(as.integer(opt$seed))

dna <- ape::read.dna(opt$aln, format = "fasta")
d <- read.delim(opt$dates, stringsAsFactors = FALSE, colClasses = c("character", "numeric"))   # IDs such as 103 must stay text, or they index the alignment by position
d <- d[d[[1]] %in% rownames(dna), ]
dna <- dna[d[[1]], ]
days <- as.integer(d[[2]])
if (nrow(dna) < 3) stop("fewer than 3 dated sequences")

pmf_gamma <- function(mean, sd, maxd = 120) {
  shape <- (mean / sd)^2; scale <- sd^2 / mean
  x <- diff(pgamma(0:maxd, shape = shape, scale = scale))
  x / sum(x)
}
w <- pmf_gamma(num("gen-mean"), num("gen-sd"))
f <- pmf_gamma(num("inc-mean"), num("inc-sd"))
data <- outbreaker2::outbreaker_data(dna = dna, dates = days, ids = rownames(dna), w_dens = w, f_dens = f)
iter <- as.integer(opt$iter); every <- as.integer(opt$`sample-every`)
cfg <- outbreaker2::create_config(n_iter = iter, sample_every = every, move_kappa = FALSE, init_kappa = 1, init_tree = "star",
                                  find_import = FALSE, pb = FALSE)
res <- outbreaker2::outbreaker(data, cfg)

burn <- ceiling(iter * num("burnin"))
post <- res[res$step > burn, ]
ids <- rownames(dna)
ac <- post[, grep("^alpha_", names(post)), drop = FALSE]              # sampled infector index per case (NA = none / external)
N <- ncol(ac)
rows <- list()
for (j in seq_len(N)) {
  a <- ac[[j]]
  tab <- table(factor(ifelse(is.na(a), "none", ids[as.integer(a)]), levels = unique(c(ids, "none"))))
  tab <- tab[tab > 0] / nrow(post)
  for (nm in names(tab)) rows[[length(rows) + 1]] <- data.frame(infector = ifelse(nm == "none", "unsampled", nm), infectee = ids[j],
                                                                 probability = round(as.numeric(tab[nm]), 4), stringsAsFactors = FALSE)
}
links <- do.call(rbind, rows)
links <- links[order(links$infectee, -links$probability), ]
write.table(links, paste0(opt$out, "_links.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# outbreaker2's basic model gives every case except the earliest a sampled infector (it has no "unsampled source" state here), so the share of cases
# with a sampled infector is always (N-1)/N and says nothing: NO reproduction number is reported from this method (use TransPhylo for that).
# The support values are posterior frequencies of the single best infector given that assumption; in a simulated outbreak with 10% of hosts unsampled
# they were over-confident (all >= 0.5 while ~70% of the top links were right).
sm <- function(x) c(mean = mean(x), lower = unname(quantile(x, 0.025)), upper = unname(quantile(x, 0.975)))
mu <- if ("mu" %in% names(post)) sm(post$mu) else c(mean = NA, lower = NA, upper = NA)
out <- data.frame(parameter = c("mutation rate (per site per day)", "mcmc_samples_after_burnin"),
                  mean = c(mu["mean"], nrow(post)), lower95 = c(mu["lower"], NA), upper95 = c(mu["upper"], NA))
write.table(out, paste0(opt$out, "_params.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("outbreaker2 finished: ", nrow(post), " posterior samples, ", nrow(links), " link rows\n", sep = "")
