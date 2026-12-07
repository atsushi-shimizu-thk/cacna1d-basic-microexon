# @kind: tool  Mk ancestral states on tree52 (phytools fitMk + ancr, marginal), codings A and B, two branch-length sets
# usage: Rscript lib/mk.R <ledger52.tsv> <outdir> <tree_timetree.nwk or NA> <tree_unit.nwk>
# Coding A: position 5 = K / notK. Models ER and ARD (both reported; AICc decides which is the main one, in step 80).
# Coding B: net charge -1..+4, ordered: transitions between adjacent states only, one rate. States are recoded as
#           letters A..F (A=-1 ... F=+4) so that the state order never depends on the locale.
# Root prior: flat (pi = "equal"). Each fit: default start + 10 random starts (seed fixed); the best logLik is kept
# and all logLik values are logged. Rates at a boundary are reported as they are.
suppressPackageStartupMessages({library(ape); library(phytools)})
args <- commandArgs(trailingOnly = TRUE)
ledger_path <- args[1]; outdir <- args[2]; tt_path <- args[3]; unit_path <- args[4]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(20261119)
cat("R:", R.version.string, "\nphytools:", as.character(packageVersion("phytools")), "\nape:", as.character(packageVersion("ape")), "\n")
writeLines(c(paste0("R\t", R.version.string), paste0("phytools\t", packageVersion("phytools")), paste0("ape\t", packageVersion("ape"))),
           file.path(outdir, "mk_versions.txt"))

led <- read.delim(ledger_path, stringsAsFactors = FALSE, check.names = FALSE, quote = "", colClasses = "character")
led <- led[led$species != "", ]
leaf <- gsub(" ", "_", led$species)
xA <- setNames(ifelse(led$pos5 == "K", "K", "notK"), leaf)
net <- as.integer(gsub("\\+", "", led$net))
codeB <- c("A", "B", "C", "D", "E", "F"); names(codeB) <- as.character(-1:4)
if (any(!(as.character(net) %in% names(codeB)))) stop("net outside -1..+4")
xB <- setNames(unname(codeB[as.character(net)]), leaf)
if (length(unique(xB)) != 6) stop("coding B: not all 6 states observed")

ordB <- matrix(0, 6, 6, dimnames = list(codeB, codeB))
for (i in 1:5) { ordB[i, i + 1] <- 1; ordB[i + 1, i] <- 1 }

fits <- list(); marg <- list(); nfail <- 0; nrun <- 0
one_fit <- function(tree, x, model, label) {
  best <- NULL; lls <- c()
  for (s in 0:10) {
    f <- tryCatch(suppressWarnings(fitMk(tree, x, model = model, pi = "equal", rand_start = (s > 0))), error = function(e) NULL)
    if (is.null(f)) { lls <- c(lls, NA); next }
    lls <- c(lls, as.numeric(logLik(f)))
    if (is.null(best) || as.numeric(logLik(f)) > as.numeric(logLik(best))) best <- f
  }
  cat(sprintf("  %-28s logLik over 11 starts: %s\n", label, paste(sprintf("%.4f", lls), collapse = " ")))
  best
}
run_tree <- function(path, tname) {
  tree <- read.tree(path)
  if (is.null(tree$node.label) || any(tree$node.label == "")) stop("tree without node labels: ", path)
  if (!setequal(tree$tip.label, leaf)) stop("tip labels differ from the ledger: ", path)
  specs <- list(list("A", "ER", xA, "ER"), list("A", "ARD", xA, "ARD"), list("B", "ORD", xB, ordB))
  for (sp in specs) {
    coding <- sp[[1]]; mname <- sp[[2]]; x <- sp[[3]][tree$tip.label]; model <- sp[[4]]
    key <- paste(tname, coding, mname, sep = "_")
    fit <- one_fit(tree, x, model, key)
    if (is.null(fit)) { nfail <<- nfail + 1; cat("  FAIL fit", key, "\n"); next }
    Q <- as.Qmatrix(fit); Q <- matrix(as.numeric(Q), nrow(Q), ncol(Q), dimnames = dimnames(Q))
    k <- length(fit$rates); n <- length(tree$tip.label); ll <- as.numeric(logLik(fit))
    aic <- -2 * ll + 2 * k; aicc <- aic + 2 * k * (k + 1) / (n - k - 1)
    anc <- tryCatch(ancr(fit, type = "marginal"), error = function(e) NULL)
    if (is.null(anc)) { nfail <<- nfail + 1; cat("  FAIL ancr", key, "\n"); next }
    ace <- anc$ace
    rn <- rownames(ace)
    if (all(grepl("^[0-9]+$", rn))) lab <- tree$node.label[as.integer(rn) - n] else lab <- rn   # node numbers (phytools 2.1) or labels
    if (length(lab) != tree$Nnode || !setequal(lab, tree$node.label)) stop("ancr rows do not map onto the node labels")
    fits[[key]] <<- data.frame(tree = tname, coding = coding, model = mname, logLik = sprintf("%.6f", ll), k = k,
                               AIC = sprintf("%.4f", aic), AICc = sprintf("%.4f", aicc),
                               rates = paste(sprintf("%.8g", fit$rates), collapse = ";"),
                               states = paste(colnames(Q), collapse = ";"), stringsAsFactors = FALSE)
    write.table(format(Q, digits = 15, scientific = TRUE), file.path(outdir, paste0("mk_Q_", key, ".tsv")), sep = "\t", quote = FALSE, col.names = NA)
    for (j in seq_len(ncol(ace)))
      marg[[paste(key, j)]] <<- data.frame(tree = tname, coding = coding, model = mname, node = lab, state = colnames(ace)[j],
                                           prob = sprintf("%.10f", ace[, j]), stringsAsFactors = FALSE)
    nrun <<- nrun + 1
    cat(sprintf("  ok  %-28s logLik=%.4f k=%d AICc=%.3f rates=%s\n", key, ll, k, aicc, paste(sprintf("%.5g", fit$rates), collapse = ";")))
  }
}
if (!is.na(tt_path) && tt_path != "NA" && file.exists(tt_path)) run_tree(tt_path, "time") else { nfail <- nfail + 3; cat("  FAIL time tree missing:", tt_path, "\n") }
run_tree(unit_path, "unit")
if (length(fits)) write.table(do.call(rbind, fits), file.path(outdir, "mk_fits.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (length(marg)) write.table(do.call(rbind, marg), file.path(outdir, "mk_marginals.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(letter = codeB, net = names(codeB)), file.path(outdir, "mk_codingB_states.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("GUARD_SUMMARY stage=70_mk run=%d skip=0 fail=%d na=0 total=%d\n", nrun, nfail, nrun + nfail))
quit(status = ifelse(nfail > 0 || nrun == 0, 1, 0))
