# Simulates a transmission outbreak with TransPhylo (known infectors) for tests/test_transmission.py:  Rscript sim_transphylo_outbreak.R <outdir> <seed>
# Writes sim.nwk, timetree.nexus (tips T<k>|S), sample_table.tsv and truth.tsv (infectee, infector; "none" = index case, "unsampled").
suppressPackageStartupMessages({library(TransPhylo); library(ape)})
a <- commandArgs(TRUE); out <- a[1]; seed <- as.integer(a[2])
set.seed(seed)
ws <- 4; wsc <- 10/365.25/4          # generation time ~ Gamma(shape 4, scale), mean 10 days (in years)
simu <- simulateOutbreak(off.r = 1.5, w.shape = ws, w.scale = wsc, pi = 0.9, ws.shape = ws, ws.scale = wsc, dateStartOutbreak = 2023.0, dateT = 2023.22)
ptree <- extractPTree(simu); phy <- phyloFromPTree(ptree)
labs <- phy$tip.label
ttr <- extractTTree(simu); tt <- ttr$ttree; nam <- ttr$nam
# sampling time of each sampled host = tip height in calendar time
ct <- simu$ctree
tipdate <- ptree$ptree[seq_along(labs), 1]
names(tipdate) <- labs
todate <- function(x) format(as.Date(round((x - floor(x)) * 365.25), origin = paste0(floor(x), "-01-01")))
dir.create(out, showWarnings = FALSE)
phy2 <- phy; phy2$tip.label <- paste0("T", labs, "|S")
write.tree(phy2, file = file.path(out, "sim.nwk"))
cat("#NEXUS\nBegin Trees;\n tree tree1 = ", write.tree(phy2), "\nEnd;\n", file = file.path(out, "timetree.nexus"), sep = "")
write.table(data.frame(sample_id = paste0("T", labs), collection_date = todate(tipdate)), file.path(out, "sample_table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# truth among sampled hosts: infector index in `nam` order -> label
infidx <- tt[, 3]
ns <- length(nam)
inf_lab <- ifelse(infidx == 0, "none", ifelse(infidx <= ns, paste0("T", nam[pmin(pmax(infidx, 1), ns)]), "unsampled"))
truth <- data.frame(infectee = paste0("T", nam), infector = inf_lab[seq_len(ns)], stringsAsFactors = FALSE)
write.table(truth, file.path(out, "truth.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("hosts:", length(nam), " tips:", length(labs), " last sample:", max(tipdate), "\n")
