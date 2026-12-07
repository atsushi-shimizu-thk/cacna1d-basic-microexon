# @kind: tool  R7: phylogenetic test of correlated evolution between net charge > 0 (X) and electroreception (Y)
# usage: Rscript lib/pagel.R <ledger52.tsv> <outdir> <tree_timetree.nwk> <dry|run>
# Spec fixed 2026-11-20 to 2026-11-23, before the run: M0, M0h, M1, M2; untested = unknown; bootstrap 1,000 under the
#       best independent model; M2 rule and restarts fixed in advance; nesting order = convergence check; one fixed root prior.
# States (corHMM, collapse = FALSE): 1 = X0Y0, 2 = X0Y1, 3 = X1Y0, 4 = X1Y1 (asserted against corHMM's legend).
suppressPackageStartupMessages({library(ape); library(corHMM); library(phytools); library(expm); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
ledger_path <- args[1]; outdir <- args[2]; tree_path <- args[3]; mode <- args[4]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
envint <- function(k, d) { v <- Sys.getenv(k, ""); if (v == "") d else as.integer(v) }
SEED      <- 20261122L
NSIM      <- envint("R7_NSIM", if (mode == "dry") 20L else 1000L)
NMAP      <- envint("R7_NMAP", if (mode == "dry") 10L else 100L)
NSTART    <- envint("R7_NSTART", 11L)   # real-data fits: corHMM random starts (seeds SEED+1..). R7_NSTART is for development tests only; the package never sets it
NSTART_RE <- 33L          # one rerun of a fit that breaks the nesting order
BOOT_RAND <- 2L           # bootstrap fits: 2 corHMM random starts + 1 warm start (observed-data MLE of the same model)
TOL       <- 0.01         # nesting tolerance and "same optimum" tolerance (logL units)
CHK_B_N   <- 50L          # check B (README 4c-21): bootstrap replicates 1..50 refitted with NSTART random + the same warm starts
CHK_B_RISE <- 0.1         # ... a replicate counts when LR_M1 or LR_M2 rises by more than this
CHK_B_MAX <- 3L           # ... this many or more -> the step fails and no P is reported
PASS_DWELL <- 0.1         # Q1 (README 4c-22): a within-branch visit to X0Y1 shorter than this (Myr) = pass-through
UPPER     <- 100          # corHMM upper bound of a rate (per Myr); rates >= UPPER - 1e-6 are listed (README 4c-23)
CORES     <- envint("R7_CORES", max(1L, min(14L, detectCores() - 2L)))
T_START   <- proc.time()[["elapsed"]]
log_ <- function(...) { cat(sprintf(...), "\n", sep = ""); flush.console() }
log_("R7 pagel: mode=%s NSIM=%d NMAP=%d NSTART=%d BOOT=%d+warm cores=%d seed=%d", mode, NSIM, NMAP, NSTART, BOOT_RAND, CORES, SEED)
vers <- c(R = R.version.string, corHMM = as.character(packageVersion("corHMM")), ape = as.character(packageVersion("ape")), phytools = as.character(packageVersion("phytools")),
          nloptr = as.character(packageVersion("nloptr")), expm = as.character(packageVersion("expm")))
writeLines(paste(names(vers), vers, sep = "\t"), file.path(outdir, "r7_versions.txt"))
log_("%s", paste(names(vers), vers, sep = "=", collapse = " "))

# ---------------- data ----------------
tree <- read.tree(tree_path); tree$node.label <- NULL
if (!is.binary(tree) || is.null(tree$edge.length) || any(tree$edge.length <= 0)) stop("tree must be binary with positive branch lengths")
led <- read.delim(ledger_path, stringsAsFactors = FALSE, check.names = FALSE, quote = "", colClasses = "character")
led <- led[led$species != "", ]
sp <- gsub(" ", "_", led$species)
if (!setequal(sp, tree$tip.label) || length(sp) != 52) stop("ledger species != tree tips (or not 52)")
net <- as.integer(gsub("\\+", "", led$net)); if (any(is.na(net))) stop("net not integer")
er <- led$er
if (!all(er %in% c("present", "present (validated)", "absent", "untested"))) stop("unexpected er value: ", paste(unique(er), collapse = ","))
X <- ifelse(net > 0, "1", "0")
Ymain <- ifelse(er %in% c("present", "present (validated)"), "1", ifelse(er == "absent", "0", "?"))
untested <- er == "untested"
variants <- list(unknown = Ymain, all_absent = ifelse(untested, "0", Ymain), all_present = ifelse(untested, "1", Ymain))
counts <- table(X = X, ER = er)
log_("data: X=1 %d / X=0 %d; ER present %d, absent %d, untested %d", sum(X == "1"), sum(X == "0"),
     sum(Ymain == "1"), sum(Ymain == "0"), sum(untested))
mkdata <- function(Y) data.frame(sp = sp, X = X, Y = Y, stringsAsFactors = FALSE)
leg <- getStateMat4Dat(mkdata(Ymain), model = "ARD", dual = FALSE, collapse = FALSE)$legend
if (!identical(unname(leg), c("0_0", "0_1", "1_0", "1_1"))) stop("corHMM state legend differs from 0_0,0_1,1_0,1_1: ", paste(leg, collapse = ","))

# ---------------- models (index matrices; 0 = not allowed) ----------------
# parameter meaning in M1: 1 Ygain|X0 (1->2) 2 Ygain|X1 (3->4) 3 Yloss|X0 (2->1) 4 Yloss|X1 (4->3)
#                          5 Xgain|Y0 (1->3) 6 Xgain|Y1 (2->4) 7 Xloss|Y0 (3->1) 8 Xloss|Y1 (4->2)
idx4 <- function(v) { m <- matrix(0L, 4, 4); m[1,2] <- v[1]; m[3,4] <- v[2]; m[2,1] <- v[3]; m[4,3] <- v[4]
                      m[1,3] <- v[5]; m[2,4] <- v[6]; m[3,1] <- v[7]; m[4,2] <- v[8]; m }
M1 <- idx4(1:8)
M0 <- idx4(c(1, 1, 2, 2, 3, 3, 4, 4))
M2 <- idx4(c(0, 1, 2, 3, 4, 5, 6, 7))              # Y gain on an X = 0 background fixed to 0
M0h <- matrix(0L, 8, 8)
M0h[1:4, 1:4] <- M0; M0h[5:8, 5:8] <- ifelse(M0 > 0, M0 + 4L, 0L)
for (s in 1:4) { M0h[s, s + 4] <- 9L; M0h[s + 4, s] <- 9L }   # rate-class switching: one rate (ER) both ways
chk <- getFullMat(list(M0, M0), equateStateMatPars(getRateCatMat(2), list(c(1, 2))))
if (!all((chk > 0) == (M0h > 0))) stop("M0h pattern differs from getFullMat")
MODELS <- list(M0 = list(rm = M0, rc = 1), M0h = list(rm = M0h, rc = 2), M1 = list(rm = M1, rc = 1), M2 = list(rm = M2, rc = 1))
ROOTP <- function(rc) rep(1 / (4 * rc), 4 * rc)     # root prior: flat over all (hidden) states, every model, every fit
NT <- length(tree$tip.label)
aicc <- function(ll, k) -2 * ll + 2 * k * (NT / (NT - k - 1))

# ---------------- one corHMM call; parameters back as a vector by index ----------------
pvec <- function(f, rm) sapply(seq_len(max(rm)), function(k) f$solution[which(rm == k)[1]])
call_corhmm <- function(dat, m, seed = NULL, ip = NULL) {
  if (!is.null(seed)) set.seed(seed)
  f <- tryCatch(suppressWarnings(suppressMessages(capture.output(
         res <- corHMM(tree, dat, rate.cat = m$rc, rate.mat = m$rm, root.p = ROOTP(m$rc), node.states = "none",
                       collapse = FALSE, nstarts = if (is.null(ip)) 1 else 0, ip = ip, n.cores = 1)))), error = function(e) NULL)
  if (is.null(f) || !exists("res")) return(NULL)
  list(ll = res$loglik, p = pvec(res, m$rm))
}
# Warm starts from the nested fits (same data): the bigger model starts at the point where it equals the smaller one.
# M1 <- M0: c(Yg,Yg,Yl,Yl,Xg,Xg,Xl,Xl) ; M1 <- M2: q(1->2) = 1e-6 + the 7 rates ; M2 <- M0: c(Yg,Yl,Yl,Xg,Xg,Xl,Xl) ;
# M0h <- M0: the M0 rates in both classes + switching 1e-4. (Rates below 1e-9 are raised to 1e-9, the lower bound.)
up <- function(to, from, p) { p <- pmax(p, 1e-9)
  if (to == "M1" && from == "M0") return(p[c(1, 1, 2, 2, 3, 3, 4, 4)])
  if (to == "M1" && from == "M2") return(c(1e-6, p))
  if (to == "M2" && from == "M0") return(p[c(1, 2, 2, 3, 3, 4, 4)])
  if (to == "M0h" && from == "M0") return(c(p, p, 1e-4))
  stop("no nesting map ", from, " -> ", to) }
WARM_FROM <- list(M0 = character(0), M2 = "M0", M1 = c("M0", "M2"), M0h = "M0")
fit_model <- function(dat, mname, nstart, seed0, warm = list()) {
  m <- MODELS[[mname]]
  jobs <- c(lapply(seq_len(nstart), function(i) list(seed = seed0 + i)), lapply(warm, function(w) list(ip = w)))
  starts <- mclapply(jobs, function(j) if (is.null(j$ip)) call_corhmm(dat, m, seed = j$seed) else call_corhmm(dat, m, ip = j$ip),
                     mc.cores = CORES, mc.preschedule = FALSE)
  starts <- lapply(starts, function(s) if (is.list(s)) s else NULL)   # a worker error (try-error) counts as a failed start
  lls <- sapply(starts, function(s) if (is.null(s)) NA_real_ else s$ll)
  names(lls) <- c(paste0("r", seq_len(nstart)), if (length(warm)) paste0("warm_", names(warm)) else character(0))
  if (all(is.na(lls))) return(NULL)
  b <- which.max(lls)
  list(model = mname, ll = unname(lls[b]), p = starts[[b]]$p, k = max(m$rm), lls = lls,
       n_best = sum(!is.na(lls) & lls >= lls[b] - TOL))
}

# ---------------- independent likelihood (pruning, expm) to check corHMM ----------------
Qof <- function(m, p) { Q <- matrix(0, nrow(m$rm), ncol(m$rm)); Q[m$rm > 0] <- p[m$rm[m$rm > 0]]; diag(Q) <- -rowSums(Q); Q }
tipliks <- function(Y, rc) {
  L <- matrix(0, NT, 4 * rc); rownames(L) <- sp
  for (i in seq_len(NT)) {
    xs <- if (X[i] == "1") 1 else 0; ys <- if (Y[i] == "?") c(0, 1) else as.integer(Y[i])
    for (y in ys) { s <- 1 + 2 * xs + y; L[i, s + 4 * (0:(rc - 1))] <- 1 }
  }
  L[tree$tip.label, , drop = FALSE]
}
prune <- function(Q, L, rootp) {
  tr <- reorder(tree, "postorder"); n <- nrow(Q); part <- matrix(1, NT + tr$Nnode, n); part[1:NT, ] <- L; lsc <- 0
  for (e in seq_len(nrow(tr$edge))) {
    a <- tr$edge[e, 1]; d <- tr$edge[e, 2]
    part[a, ] <- part[a, ] * as.vector(expm(Q * tr$edge.length[e]) %*% part[d, ])
    if (e == nrow(tr$edge) || tr$edge[e + 1, 1] != a) { s <- sum(part[a, ]); part[a, ] <- part[a, ] / s; lsc <- lsc + log(s) }
  }
  root <- NT + 1; list(ll = lsc + log(sum(rootp * part[root, ])), rootpost = rootp * part[root, ] / sum(rootp * part[root, ]))
}

# ---------------- fit one data set (4 models) + nesting check (one rerun with more starts) ----------------
nest_ok <- function(F) c(M1_ge_M0 = F$M1$ll >= F$M0$ll - TOL, M1_ge_M2 = F$M1$ll >= F$M2$ll - TOL, M0h_ge_M0 = F$M0h$ll >= F$M0$ll - TOL)
fit_all <- function(dat, tag, seed0) {
  F <- list(); checkA <- list(); warmof <- function(mn) setNames(lapply(WARM_FROM[[mn]], function(fr) up(mn, fr, F[[fr]]$p)), WARM_FROM[[mn]])
  for (mn in c("M0", "M2", "M1", "M0h")) {
    j <- match(mn, names(MODELS)); F[[mn]] <- fit_model(dat, mn, NSTART, seed0 + 1000L * j, warmof(mn))
    if (is.null(F[[mn]])) stop("all starts failed: ", tag, " ", mn)
    log_("  %-12s %-4s logL=%.4f k=%d n_best=%d/%d  starts: %s", tag, mn, F[[mn]]$ll, F[[mn]]$k, F[[mn]]$n_best, length(F[[mn]]$lls),
         paste(sprintf("%.3f", F[[mn]]$lls), collapse = " "))
    # check A (README 4c-20): maximum reached by one start only -> refit once with NSTART_RE random + the same warm starts, keep the higher
    a1 <- F[[mn]]; A <- data.frame(variant = tag, model = mn, logL_first = sprintf("%.6f", a1$ll), n_best_first = a1$n_best,
                                   n_starts_first = length(a1$lls), refit = FALSE, logL_A = "", n_best_A = NA, used = "first")
    if (a1$n_best == 1) {
      a2 <- fit_model(dat, mn, NSTART_RE, seed0 + 70000L + 1000L * j, warmof(mn)); A$refit <- TRUE
      if (!is.null(a2)) { A$logL_A <- sprintf("%.6f", a2$ll); A$n_best_A <- a2$n_best
                          if (a2$ll > a1$ll) { F[[mn]] <- a2; A$used <- "A" } }
      log_("  %-12s %-4s CHECK A (1 start at the max): refit %d starts logL=%s n_best=%s -> use %s", tag, mn, NSTART_RE, A$logL_A, A$n_best_A, A$used)
    }
    checkA[[mn]] <- A
  }
  ok <- nest_ok(F); rerun <- character(0)
  if (!all(ok)) {
    need <- unique(c(if (!ok[["M1_ge_M0"]] || !ok[["M1_ge_M2"]]) "M1", if (!ok[["M0h_ge_M0"]]) "M0h"))
    for (mn in need) { F[[mn]] <- fit_model(dat, mn, NSTART_RE, seed0 + 50000L + match(mn, names(MODELS)) * 1000L, warmof(mn)); rerun <- c(rerun, mn)
                       log_("  %-12s %-4s RERUN (%d starts) logL=%.4f", tag, mn, NSTART_RE, F[[mn]]$ll) }
    ok <- nest_ok(F)
  }
  F <- F[names(MODELS)]; attr(F, "nest") <- ok; attr(F, "rerun") <- rerun; attr(F, "checkA") <- do.call(rbind, checkA); F
}

fails <- 0L; nfit <- 0L
starts_rows <- list(); model_rows <- list(); nest_rows <- list(); check_rows <- list(); FITS <- list(); checkA_rows <- list()
t_fix0 <- proc.time()[["elapsed"]]
for (v in names(variants)) {
  dat <- mkdata(variants[[v]])
  F <- fit_all(dat, v, SEED + 100000L * match(v, names(variants)))
  FITS[[v]] <- F; ok <- attr(F, "nest"); checkA_rows[[v]] <- attr(F, "checkA")
  nest_rows[[v]] <- data.frame(variant = v, M1_ge_M0 = ok[1], M1_ge_M2 = ok[2], M0h_ge_M0 = ok[3],
                               all_ok = all(ok), rerun = paste(attr(F, "rerun"), collapse = ","), row.names = NULL)
  log_("  %-12s nesting: M1>=M0 %s  M1>=M2 %s  M0h>=M0 %s  -> %s", v, ok[1], ok[2], ok[3], if (all(ok)) "ok" else "NG")
  if (!all(ok)) fails <- fails + 1L
  for (mn in names(F)) {
    f <- F[[mn]]; nfit <- nfit + 1L
    starts_rows[[paste(v, mn)]] <- data.frame(variant = v, model = mn, start = names(f$lls), logL = sprintf("%.6f", f$lls))
    pr <- prune(Qof(MODELS[[mn]], f$p), tipliks(variants[[v]], MODELS[[mn]]$rc), ROOTP(MODELS[[mn]]$rc))
    d <- abs(pr$ll - f$ll)
    check_rows[[paste(v, mn)]] <- data.frame(variant = v, model = mn, corHMM_logL = sprintf("%.8f", f$ll),
                                             independent_logL = sprintf("%.8f", pr$ll), abs_diff = sprintf("%.2e", d), ok = d < 1e-6)
    if (d >= 1e-6) { fails <- fails + 1L; log_("  FAIL independent likelihood differs: %s %s %.3g", v, mn, d) }
    FITS[[v]][[mn]]$rootpost <- pr$rootpost
  }
}
t_fix <- proc.time()[["elapsed"]] - t_fix0
log_("real-data and sensitivity fits: %.1f s", t_fix)

# ---------------- table for each variant ----------------
for (v in names(variants)) {
  F <- FITS[[v]]; a <- sapply(F, function(f) aicc(f$ll, f$k))
  for (mn in names(F)) {
    f <- F[[mn]]
    model_rows[[paste(v, mn)]] <- data.frame(variant = v, model = mn, logL = sprintf("%.4f", f$ll), k = f$k,
      AICc = sprintf("%.3f", a[[mn]]), dAICc = sprintf("%.3f", a[[mn]] - min(a)), n_best = f$n_best,
      n_starts = length(f$lls), rates = paste(sprintf("%.6g", f$p), collapse = ";"),
      at_upper = { u <- which(f$p >= UPPER - 1e-6); if (length(u)) paste(u, collapse = ",") else "-" }, stringsAsFactors = FALSE)
  }
}
models_tab <- do.call(rbind, model_rows)

# ---------------- parametric bootstrap (main variant only) ----------------
FM <- FITS$unknown
a_main <- sapply(FM, function(f) aicc(f$ll, f$k))
NULLM <- if (a_main[["M0"]] <= a_main[["M0h"]]) "M0" else "M0h"
log_("bootstrap null (best independent model by AICc) = %s  [AICc M0 %.3f / M0h %.3f]", NULLM, a_main[["M0"]], a_main[["M0h"]])
Qn <- Qof(MODELS[[NULLM]], FM[[NULLM]]$p); rootsim <- FM[[NULLM]]$rootpost
set.seed(SEED)
simY <- function() {
  tr <- reorder(tree, "cladewise"); st <- integer(NT + tr$Nnode); st[NT + 1] <- sample.int(length(rootsim), 1, prob = rootsim)
  for (e in seq_len(nrow(tr$edge))) { P <- expm(Qn * tr$edge.length[e]); st[tr$edge[e, 2]] <- sample.int(ncol(P), 1, prob = pmax(P[st[tr$edge[e, 1]], ], 0)) }
  comb <- ((st[1:NT] - 1L) %% 4L) + 1L
  data.frame(sp = tr$tip.label, X = ifelse(comb >= 3, "1", "0"), Y = ifelse(comb %in% c(2L, 4L), "1", "0"), stringsAsFactors = FALSE)
}
sims <- lapply(seq_len(NSIM), function(i) { s <- simY(); s <- s[match(sp, s$sp), ]; s$Y[untested] <- "?"; s })
simtab <- do.call(rbind, lapply(seq_len(NSIM), function(i) data.frame(sim = i, sp = sims[[i]]$sp, X = sims[[i]]$X, Y = sims[[i]]$Y)))
write.table(simtab, file.path(outdir, "r7_bootstrap_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# nr corHMM random starts + warm starts: observed-data MLE of the same model, nested fits of this replicate (R = fits so far)
boot_best <- function(dat, mn, nr, b, R) {
  m <- MODELS[[mn]]; w <- c(list(obs = FM[[mn]]$p), setNames(lapply(WARM_FROM[[mn]], function(fr) up(mn, fr, R[[fr]]$p)), WARM_FROM[[mn]]))
  r <- c(lapply(seq_len(nr), function(j) call_corhmm(dat, m, seed = b + j)), lapply(w, function(x) call_corhmm(dat, m, ip = x)))
  ll <- sapply(r, function(z) if (is.null(z)) NA_real_ else z$ll)
  if (all(is.na(ll))) list(ll = NA_real_, p = NULL) else r[[which.max(ll)]] }
boot_one <- function(i) {
  dat <- sims[[i]]; out <- c(sim = i)
  if (length(unique(dat$X)) < 2 || length(unique(dat$Y[dat$Y != "?"])) < 2) {
    cat(sprintf("%d\n", i), file = PROG, append = TRUE)
    return(c(out, M0 = NA, M0h = NA, M1 = NA, M2 = NA, nest = NA, rerun = 0, fittable = 0)) }
  base <- SEED + 1000000L + 1000L * i; R <- list()
  best <- function(mn, nr, b) boot_best(dat, mn, nr, b, R)
  for (mn in c("M0", "M2", "M1", "M0h")) { R[[mn]] <- best(mn, BOOT_RAND, base + 100L * match(mn, names(MODELS))); if (is.na(R[[mn]]$ll)) break }
  L <- sapply(names(MODELS), function(mn) if (is.null(R[[mn]])) NA_real_ else R[[mn]]$ll)
  ok <- function(L) !any(is.na(L)) && L[["M1"]] >= L[["M0"]] - TOL && L[["M1"]] >= L[["M2"]] - TOL && L[["M0h"]] >= L[["M0"]] - TOL
  rr <- 0
  if (!ok(L) && !any(is.na(L))) {   # one rerun of the fits that should be higher, with 3x random starts (+ the same warm starts)
    rr <- 1
    if (L[["M1"]] < L[["M0"]] - TOL || L[["M1"]] < L[["M2"]] - TOL) { z <- best("M1", 3L * BOOT_RAND, base + 700L); if (!is.na(z$ll) && z$ll > L[["M1"]]) L[["M1"]] <- z$ll }
    if (L[["M0h"]] < L[["M0"]] - TOL) { z <- best("M0h", 3L * BOOT_RAND, base + 800L); if (!is.na(z$ll) && z$ll > L[["M0h"]]) L[["M0h"]] <- z$ll }
  }
  cat(sprintf("%d\n", i), file = PROG, append = TRUE)
  c(out, L, nest = as.numeric(ok(L)), rerun = rr, fittable = 1)
}
PROG <- file.path(outdir, "r7_bootstrap_progress.txt"); cat("", file = PROG)   # one line per finished simulation (wc -l to watch)
t_b0 <- proc.time()[["elapsed"]]
B <- mclapply(seq_len(NSIM), boot_one, mc.cores = CORES, mc.preschedule = FALSE)
bad <- sapply(B, function(b) inherits(b, "try-error") || is.null(b))
if (any(bad)) { log_("  %d bootstrap workers returned an error", sum(bad)); B[bad] <- lapply(which(bad), function(i) c(sim = i, M0 = NA, M0h = NA, M1 = NA, M2 = NA, nest = NA, rerun = 0, fittable = 0)) }
B <- as.data.frame(do.call(rbind, B))
t_boot <- proc.time()[["elapsed"]] - t_b0
B$LR_M1 <- 2 * (B$M1 - B[[NULLM]]); B$LR_M2 <- 2 * (B$M2 - B[[NULLM]])
write.table(B, file.path(outdir, "r7_bootstrap_fits.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# A replicate in which X or Y shows one state only cannot be fitted by corHMM; no correlation model can then improve on
# the independent one, so it enters as LR = 0 (does not reach the observed LR). P without these replicates is also given.
unfit <- B$fittable == 0; B$LR_M1[unfit] <- 0; B$LR_M2[unfit] <- 0
valid <- unfit | (!is.na(B$nest) & B$nest == 1)
n_unfit <- sum(unfit); n_nestNG <- sum(!valid); n_valid <- sum(valid); fitv <- valid & !unfit
obs_LR1 <- 2 * (FM$M1$ll - FM[[NULLM]]$ll); obs_LR2 <- 2 * (FM$M2$ll - FM[[NULLM]]$ll)
P1 <- (1 + sum(B$LR_M1[valid] >= obs_LR1 - 1e-9)) / (n_valid + 1)
P2 <- (1 + sum(B$LR_M2[valid] >= obs_LR2 - 1e-9)) / (n_valid + 1)
P1x <- (1 + sum(B$LR_M1[fitv] >= obs_LR1 - 1e-9)) / (sum(fitv) + 1)
P2x <- (1 + sum(B$LR_M2[fitv] >= obs_LR2 - 1e-9)) / (sum(fitv) + 1)
log_("bootstrap: %d sims, used %d (of these one-state = LR 0: %d), dropped for nesting NG after rerun %d, reruns %d; %.1f s", NSIM, n_valid, n_unfit, n_nestNG, sum(B$rerun), t_boot)
if (n_nestNG > 0.05 * NSIM) { fails <- fails + 1L; log_("  FAIL more than 5%% of bootstrap replicates break the nesting order after the rerun") }

# ---------------- check B (README 4c-21): were the bootstrap fits short of their maximum? ----------------
t_c0 <- proc.time()[["elapsed"]]
chk_all <- seq_len(min(CHK_B_N, NSIM)); chk_idx <- chk_all[B$fittable[chk_all] == 1]
Bc <- mclapply(chk_idx, function(i) {
  dat <- sims[[i]]; R <- list(); base <- SEED + 3000000L + 1000L * i
  for (mn in c("M0", "M2", "M1", "M0h")) { R[[mn]] <- boot_best(dat, mn, NSTART, base + 100L * match(mn, names(MODELS)), R); if (is.na(R[[mn]]$ll)) break }
  sapply(names(MODELS), function(mn) if (is.null(R[[mn]])) NA_real_ else R[[mn]]$ll) }, mc.cores = CORES, mc.preschedule = FALSE)
cb_rows <- lapply(seq_along(chk_idx), function(k) {
  i <- chk_idx[k]; old <- unlist(B[i, names(MODELS)]); new <- Bc[[k]]
  if (inherits(new, "try-error") || is.null(new)) new <- setNames(rep(NA_real_, 4), names(MODELS))
  hi <- pmax(old, new, na.rm = TRUE)
  d1 <- 2 * (hi[["M1"]] - hi[[NULLM]]) - 2 * (old[["M1"]] - old[[NULLM]]); d2 <- 2 * (hi[["M2"]] - hi[[NULLM]]) - 2 * (old[["M2"]] - old[[NULLM]])
  data.frame(sim = i, M0_old = old[["M0"]], M0h_old = old[["M0h"]], M1_old = old[["M1"]], M2_old = old[["M2"]],
             M0_refit = new[["M0"]], M0h_refit = new[["M0h"]], M1_refit = new[["M1"]], M2_refit = new[["M2"]],
             dLR_M1 = d1, dLR_M2 = d2, rises = isTRUE(d1 > CHK_B_RISE) || isTRUE(d2 > CHK_B_RISE), refit_na = any(is.na(new))) })
CB <- if (length(cb_rows)) do.call(rbind, cb_rows) else data.frame()
write.table(CB, file.path(outdir, "r7_checkB.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
n_rise <- if (nrow(CB)) sum(CB$rises) else 0L; t_chk <- proc.time()[["elapsed"]] - t_c0
checkB_ok <- n_rise < CHK_B_MAX
log_("check B: replicates %d..%d, refitted %d (fittable), LR_M1 or LR_M2 rose by > %.1f in %d (fail at >= %d) -> %s; %.1f s",
     1L, max(chk_all), length(chk_idx), CHK_B_RISE, n_rise, CHK_B_MAX, if (checkB_ok) "P stands" else "FAIL, no P reported", t_chk)
if (!checkB_ok) fails <- fails + 1L
fmtP <- function(x) if (checkB_ok) sprintf("%.4f", x) else "not reported (check B)"
log_("observed LR M1 vs %s = %.4f  P = %s (without the %d one-state replicates %s) ;  M2 vs %s = %.4f  P = %s (%s)",
     NULLM, obs_LR1, fmtP(P1), n_unfit, fmtP(P1x), NULLM, obs_LR2, fmtP(P2), fmtP(P2x))

# ---------------- stochastic mapping: how many events carry the signal ----------------
t_m0 <- proc.time()[["elapsed"]]
map_counts <- function(mn) {
  # phytools::make.simmap with the fitted Q, the same flat root prior and the same tip likelihoods as the fits.
  # (corHMM 2.8 makeSimmap cannot take a numeric root.p: `if (root.p == "flat")` on a vector stops in R >= 4.2.)
  m <- MODELS[[mn]]; Q <- Qof(m, FM[[mn]]$p)
  sn <- paste0(rep(c("0_0", "0_1", "1_0", "1_1"), m$rc), "_R", rep(seq_len(m$rc), each = 4)); dimnames(Q) <- list(sn, sn)
  L <- tipliks(Ymain, m$rc); colnames(L) <- sn
  set.seed(SEED + 7L + match(mn, names(MODELS)))
  maps <- tryCatch(suppressWarnings(suppressMessages(capture.output(mm <- phytools::make.simmap(tree, L, Q = Q, pi = ROOTP(m$rc), nsim = NMAP,
                    message = FALSE)))), error = function(e) { log_("  FAIL make.simmap %s: %s", mn, conditionMessage(e)); NULL })
  if (!is.null(maps)) maps <- if (NMAP == 1) list(mm) else mm
  if (is.null(maps)) return(NULL)
  ev <- c("Ygain_on_X1", "Ygain_on_X0", "Yloss", "Xgain", "Xloss")
  comb_of <- function(nm) { z <- regmatches(nm, regexpr("[01]_[01]", nm)); if (length(z) != length(nm)) stop("map state name not X_Y: ", paste(nm, collapse = ","))
                            1L + 2L * as.integer(substr(z, 1, 1)) + as.integer(substr(z, 3, 3)) }
  # Which end of each segment list is the tip? Decided from the data, not assumed: on tip edges whose state is fully
  # observed, the tip end must equal the observed combination in every map.
  te <- which(tree$edge[, 2] <= NT); tipc <- 1L + 2L * as.integer(X) + suppressWarnings(as.integer(Ymain)); names(tipc) <- sp
  obs <- tipc[tree$tip.label[tree$edge[te, 2]]]; use <- !is.na(obs)
  endok <- function(fun) all(sapply(maps, function(tm) all(sapply(tm$maps[te][use], function(seg) fun(comb_of(names(seg)))) == obs[use])))
  last_is_tip <- endok(function(s) s[length(s)]); first_is_tip <- endok(function(s) s[1])
  log_("  simmap %s: tip end = %s", mn, if (last_is_tip && !first_is_tip) "last" else if (first_is_tip && !last_is_tip) "first" else "UNDETERMINED")
  if (last_is_tip == first_is_tip) { if (!all(sapply(maps, function(tm) all(lengths(tm$maps[te][use]) == 1)))) stop("cannot tell the direction of map segments") }
  rev_needed <- first_is_tip && !last_is_tip
  # Q1 (README 4c-22): pass-through = a visit to X0Y1 (state 2) that starts and ends on the same branch and lasts < PASS_DWELL Myr.
  # Consecutive segments with the same X_Y (hidden-class switches) are merged first. Kinds = entry (1->2 or 4->2) x exit (2->1 or 2->4).
  ptk <- c("in1_out1", "in1_out4", "in4_out1", "in4_out4")
  evof <- function(a, b) if (a == 3 && b == 4) "Ygain_on_X1" else if (a == 1 && b == 2) "Ygain_on_X0" else
    if ((a == 2 && b == 1) || (a == 4 && b == 3)) "Yloss" else if ((a == 1 && b == 3) || (a == 2 && b == 4)) "Xgain" else "Xloss"
  cnt <- t(sapply(maps, function(tm) {
    k <- setNames(numeric(5), ev); kx <- k; pt <- setNames(numeric(4), ptk)
    for (seg in tm$maps) {
      s <- comb_of(names(seg)); dur <- as.numeric(seg); if (rev_needed) { s <- rev(s); dur <- rev(dur) }
      if (length(s) > 1) for (j in 2:length(s)) { a <- s[j - 1]; b <- s[j]; if (a == b) next; k[evof(a, b)] <- k[evof(a, b)] + 1 }
      r <- rle(s); ends <- cumsum(r$lengths); dd <- sapply(seq_along(ends), function(q) sum(dur[(ends[q] - r$lengths[q] + 1):ends[q]])); st <- r$values
      kx <- kx + if (length(st) > 1) as.numeric(table(factor(mapply(evof, st[-length(st)], st[-1]), levels = ev))) else 0
      if (length(st) > 2) for (q in 2:(length(st) - 1)) if (st[q] == 2 && dd[q] < PASS_DWELL) {
        nm <- sprintf("in%d_out%d", st[q - 1], st[q + 1]); pt[nm] <- pt[nm] + 1
        kx[evof(st[q - 1], 2)] <- kx[evof(st[q - 1], 2)] - 1; kx[evof(2, st[q + 1])] <- kx[evof(2, st[q + 1])] - 1 }
    }
    c(k, setNames(kx, paste0(ev, "_excl_pass")), setNames(pt, paste0("pass_", ptk))) }))
  # merged and unmerged sequences must give the same event counts (a hidden-class switch is not an event)
  chk_k <- cnt[, ev, drop = FALSE] - cnt[, paste0(ev, "_excl_pass"), drop = FALSE]
  pass_events <- 2 * rowSums(cnt[, paste0("pass_", ptk), drop = FALSE])
  if (any(abs(rowSums(chk_k) - pass_events) > 1e-9)) stop("pass-through bookkeeping does not add up (", mn, ")")
  smry <- function(cols) data.frame(model = mn, event = cols, mean = sprintf("%.2f", colMeans(cnt[, cols, drop = FALSE])),
             q025 = apply(cnt[, cols, drop = FALSE], 2, quantile, 0.025), q975 = apply(cnt[, cols, drop = FALSE], 2, quantile, 0.975),
             n_maps = nrow(cnt), row.names = NULL)
  out <- smry(ev); attr(out, "pass") <- rbind(smry(paste0("pass_", ptk)), smry(paste0(ev, "_excl_pass"))); out
}
mc <- lapply(unique(c("M1", NULLM)), map_counts)
if (any(sapply(mc, is.null))) fails <- fails + 1L
mapt <- do.call(rbind, mc[!sapply(mc, is.null)])
passt <- do.call(rbind, lapply(mc[!sapply(mc, is.null)], function(z) attr(z, "pass")))
if (!is.null(mapt)) write.table(mapt, file.path(outdir, "r7_simmap_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (!is.null(passt)) write.table(passt, file.path(outdir, "r7_simmap_passthrough.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
t_map <- proc.time()[["elapsed"]] - t_m0

# ---------------- decision (rules fixed in README before the run) ----------------
am <- a_main
rule1 <- checkB_ok && am[["M1"]] < am[["M0"]] && am[["M1"]] < am[["M0h"]] && P1 < 0.05
rule2 <- checkB_ok && am[["M2"]] < am[["M0"]] && am[["M2"]] < am[["M0h"]] && P2 < 0.05
models_tab$boot_P <- ""
models_tab$boot_P[models_tab$variant == "unknown" & models_tab$model == "M1"] <- fmtP(P1)
models_tab$boot_P[models_tab$variant == "unknown" & models_tab$model == "M2"] <- fmtP(P2)
write.table(models_tab, file.path(outdir, "r7_models.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, starts_rows), file.path(outdir, "r7_starts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, nest_rows), file.path(outdir, "r7_nesting.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, check_rows), file.path(outdir, "r7_selfcheck.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
CA <- do.call(rbind, checkA_rows)
write.table(CA, file.path(outdir, "r7_checkA.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

t_all <- proc.time()[["elapsed"]] - T_START
est <- t_all - t_boot - t_map - t_chk + t_boot * (1000 / NSIM) + t_map * (100 / NMAP) + t_chk * (CHK_B_N / max(1L, length(chk_all)))
md <- c(sprintf("# R7 — correlated evolution of net charge > 0 (X) and electroreception (Y) — %s", if (mode == "dry") "DRY (not a result)" else "run"),
  "", sprintf("tree: %s ; tips %d ; root prior flat ; seed %d ; cores %d", basename(tree_path), NT, SEED, CORES),
  sprintf("data (main): X=1 %d / X=0 %d ; ER present %d / absent %d / untested %d (= unknown)", sum(X == "1"), sum(X == "0"), sum(Ymain == "1"), sum(Ymain == "0"), sum(untested)),
  "", "| variant | model | logL | k | AICc | dAICc | starts at best / starts | rates at the upper bound (100) | bootstrap P |", "|:--|:--|--:|--:|--:|--:|:--|:--|--:|",
  sprintf("| %s | %s | %s | %d | %s | %s | %d/%d | %s | %s |", models_tab$variant, models_tab$model, models_tab$logL, models_tab$k,
          models_tab$AICc, models_tab$dAICc, models_tab$n_best, models_tab$n_starts, models_tab$at_upper, models_tab$boot_P),
  "", "check A (README 4c-20; maximum reached by 1 start only -> one refit with 33 random + the same warm starts):",
  if (any(CA$refit)) sprintf("- %s %s: first logL %s (1/%d at the max) ; refit logL %s (%s at the max) ; used = %s", CA$variant[CA$refit], CA$model[CA$refit],
    CA$logL_first[CA$refit], CA$n_starts_first[CA$refit], CA$logL_A[CA$refit], CA$n_best_A[CA$refit], CA$used[CA$refit]) else "- no model needed a refit",
  "", sprintf("nesting (logL M1>=M0, M1>=M2, M0h>=M0; tol %.2f): %s", TOL,
              paste(sprintf("%s=%s", names(variants), sapply(nest_rows, function(r) if (r$all_ok) "ok" else "NG")), collapse = " ")),
  sprintf("bootstrap: null = %s ; %d simulations ; used %d ; of these one-state (LR = 0) %d ; dropped for nesting NG after one rerun %d ; reruns %d",
          NULLM, NSIM, n_valid, n_unfit, n_nestNG, sum(B$rerun)),
  sprintf("check B (README 4c-21): replicates 1..%d, refitted %d (fittable) with %d random + the same warm starts ; LR_M1 or LR_M2 rose by > %.1f in %d (fail at >= %d) -> %s",
          max(chk_all), length(chk_idx), NSTART, CHK_B_RISE, n_rise, CHK_B_MAX, if (checkB_ok) "P stands" else "FAIL: P not reported"),
  sprintf("observed LR: M1 vs %s = %.4f (P = %s ; without one-state replicates %s) ; M2 vs %s = %.4f (P = %s ; %s)",
          NULLM, obs_LR1, fmtP(P1), fmtP(P1x), NULLM, obs_LR2, fmtP(P2), fmtP(P2x)),
  "", "## Decision (README 4c-12, fixed before the run)",
  sprintf("- Rule 1 (correlated evolution supported: AICc M1 < M0 and < M0h, and bootstrap P < 0.05): **%s**", if (rule1) "met" else "not met"),
  sprintf("- Rule 2 (consistent with charge as a prerequisite: AICc M2 < M0 and < M0h, and bootstrap P < 0.05): **%s**", if (rule2) "met" else "not met"),
  "- Wording in the paper in every case: \"suggestive\"; report the rows above whatever they show.",
  "", "## Stochastic maps (events carrying the signal)", "",
  if (!is.null(mapt)) c("| model | event | mean | 2.5% | 97.5% | maps |", "|:--|:--|--:|--:|--:|--:|",
    sprintf("| %s | %s | %s | %s | %s | %d |", mapt$model, mapt$event, mapt$mean, mapt$q025, mapt$q975, mapt$n_maps)) else "(failed)",
  "", sprintf("### Pass-throughs (README 4c-22): within-branch visits to X0Y1 shorter than %.1f Myr, and the counts above without them", PASS_DWELL),
  "Description only; the decision is rule 12. A pass-through is not an \"ER gain without charge\".", "",
  if (!is.null(passt)) c("| model | count | mean | 2.5% | 97.5% | maps |", "|:--|:--|--:|--:|--:|--:|",
    sprintf("| %s | %s | %s | %s | %s | %d |", passt$model, passt$event, passt$mean, passt$q025, passt$q975, passt$n_maps)) else "(failed)",
  "", sprintf("time: fits %.0f s ; bootstrap %.0f s (%d sims) ; check B %.0f s (%d refits) ; maps %.0f s (%d) ; total %.0f s", t_fix, t_boot, NSIM, t_chk, length(chk_idx), t_map, NMAP, t_all),
  sprintf("ESTIMATE for the full run (1,000 sims, 100 maps) on this machine with %d cores: %.0f min (%.1f h)", CORES, est / 60, est / 3600))
writeLines(md, file.path(outdir, "r7_result.md"))
log_("ESTIMATE full run (1000 sims, 100 maps, %d cores): %.0f min (%.1f h)", CORES, est / 60, est / 3600)
cat(sprintf("GUARD_SUMMARY stage=90_pagel run=%d skip=0 fail=%d na=0 total=%d\n", nfit + n_valid, fails, nfit + NSIM))
quit(status = ifelse(fails > 0, 1, 0))
