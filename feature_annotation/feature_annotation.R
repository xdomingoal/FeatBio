#!/usr/bin/env Rscript
# FeatBio · feature annotation
#
# Input : the processing file written by feature-enrichment.html (step 3, "Download processing
#         file"): features (featureId, rt, mz, sample columns, foldChange, pValue) + metadata (sample
#         classes, identifiers, parameters: ionMode, ppm, rtUnit, rtTolerance [s], correlationThreshold).
# Rules : annotation_rules.csv (built by build_annotation_rules.R from its adduct table and
#         nash2024_differences.csv).
#
# What it does
#   1. Isotopes: 13C chains M+0, M+1, M+2, ... for charges 1-5 (spacing 1.00335/z), plus pairwise
#      isotopes (34S, 37Cl, 18O, 15N, 13C2, ...). The charge of a feature comes from its chain.
#   2. Adducts (neutral masses): features at the same RT whose m/z values give the same neutral mass M
#      under different adduct rules form an adduct group. A neutral mass is found only by main adducts
#      (single molecule, charge 1: [M+H]+, [M+Na]+, [M+NH4]+, [M+K]+, [M+H-H2O]+ / [M-H]-, [M+Cl]-, ...;
#      column main of the rules): a group needs >= 2 features, >= 1 with a main adduct. Dimers, trimers
#      and multiply charged ions only add support. A feature gets one adduct role, and a second one only
#      when the other neutral mass has >= 2 features of its own, one a main adduct.
#   3. In-source fragments: precursor - fragment = a neutral loss of the rules (same RT).
#   4. Neutral adducts (clusters): feature - base = a neutral adduct of the rules (same RT).
#   A feature can belong to several annotation groups at once, with different roles: e.g. it can be
#   the [M+H]+ of one molecule and an in-source fragment of another. All hypotheses are kept; the
#   "annotations" table has one row per (feature, group, role). Isotope chains are a separate entity:
#   they describe one ion (M+0, M+1, ...) rather than a relation between ions, so they are not counted
#   in n_annotation_groups / multiple_annotations of the feature table.
#   Evidence required for every link between two features: m/z difference within `ppm` (relative to
#   the heavier ion), retention times within `rtTolerance` seconds and, when there are sample columns,
#   an intensity correlation r >= `correlationThreshold` (peaks of one molecule rise and fall
#   together across samples). This is the parameter correlationFilter of the processing file (on
#   when missing); --correlation-filter / --no-correlation-filter override it. 13C isotopes must also
#   have a plausible intensity ratio (each peak of the chain smaller than the previous one, M+1 < M+0,
#   M+2 < M+1, ..., and M+1 / M+0 below what the maximum number of carbons allows); other isotope peaks
#   (34S, 37Cl, ...) must be smaller than their M+0.
#   5. Pairwise correlations among all features across the samples (retention time is NOT used), kept
#      in sparse form only for pairs with r >= correlationThreshold.
#   6. Fold change and p-value: taken from the input when given; otherwise computed from the two
#      sample classes (A vs B): log2 fold change of the mean intensities (A / B), Welch t-test on log2
#      intensities, Benjamini-Hochberg q-values.
#   Intensities <= 0 or missing are treated as missing values.
#
# Usage
#   Rscript feature_annotation/feature_annotation.R <processing.json> [-o <output prefix>] [--rules <rules.csv>]
#            [--max-isotope 6] [--no-correlations] [--correlation-filter | --no-correlation-filter]
# Output (prefix defaults to the input file name without "_processing.json"/".json")
#   <prefix>_annotation.json   parameters, counts, features, groups, annotations (column-wise tables)
#   <prefix>_features.csv      one row per feature: isotope, charge, adducts, groups, statistics, mean intensity
#   <prefix>_annotations.csv   one row per (feature, group, role)
#   <prefix>_groups.csv        one row per annotation group
#   <prefix>_correlations.csv  sparse correlations: featureId_i < featureId_j, r >= threshold
#   <prefix>_correlations.rds  the same as a symmetric sparse Matrix (dimnames = feature IDs)

suppressPackageStartupMessages({ library(jsonlite); library(Matrix) })
t0 <- Sys.time()
msg <- function(...) cat(sprintf("[%5.1fs] ", as.numeric(difftime(Sys.time(), t0, units = "secs"))), sprintf(...), "\n", sep = "")

# ---------------------------------------------------------------- arguments
args <- commandArgs(trailingOnly = TRUE)
script_path <- gsub("~\\+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))  # R writes spaces as ~+~
here <- tryCatch(dirname(normalizePath(script_path)), error = function(e) "r")
opt <- list(input = NULL, out = NULL, rules = file.path(here, "annotation_rules.csv"), maxIso = 6, cor = TRUE, corFilter = NA)
i <- 1
while (i <= length(args)) {
  a <- args[i]
  if (a %in% c("-o", "--out")) { opt$out <- args[i + 1]; i <- i + 2 }
  else if (a == "--rules") { opt$rules <- args[i + 1]; i <- i + 2 }
  else if (a == "--max-isotope") { opt$maxIso <- as.integer(args[i + 1]); i <- i + 2 }
  else if (a == "--no-correlations") { opt$cor <- FALSE; i <- i + 1 }
  else if (a == "--no-correlation-filter") { opt$corFilter <- FALSE; i <- i + 1 }
  else if (a == "--correlation-filter") { opt$corFilter <- TRUE; i <- i + 1 }
  else if (a %in% c("-h", "--help")) { h <- readLines(script_path); cat(sub("^# ?", "", h[2:(which(!grepl("^#", h))[1] - 1)]), sep = "\n"); quit(status = 0) }
  else { opt$input <- a; i <- i + 1 }
}
if (is.null(opt$input)) stop("Usage: Rscript feature_annotation/feature_annotation.R <processing.json> [-o prefix] [--rules rules.csv]")
if (is.null(opt$out)) opt$out <- sub("(_processing)?\\.json$", "", opt$input)

# ---------------------------------------------------------------- input
msg("Reading %s", opt$input)
J <- fromJSON(opt$input, simplifyVector = TRUE)
if (!isTRUE(J$format %in% c("featbio-feature-enrichment", "pathexplorer-feature-enrichment")))   # the second: files saved before the app was renamed
   warning("Unexpected format: ", J$format)
cols <- J$features$columns
FM <- J$features$data
if (is.list(FM)) FM <- do.call(rbind, lapply(FM, function(r) vapply(r, function(v) if (is.null(v)) NA_real_ else as.numeric(v), 0)))
storage.mode(FM) <- "double"
nc <- length(cols)
stopifnot(cols[1:3] == c("featureId", "rt", "mz"), cols[nc - 1] == "foldChange", cols[nc] == "pValue")
fid <- as.integer(FM[, 1]); rt_in <- FM[, 2]; mz <- FM[, 3]
sampleNames <- if (nc > 5) cols[4:(nc - 2)] else character(0)
X <- FM[, seq_along(sampleNames) + 3, drop = FALSE]; colnames(X) <- sampleNames
X[!is.finite(X) | X <= 0] <- NA                       # 0 / empty = not detected
fc_in <- FM[, nc - 1]; p_in <- FM[, nc]
n <- length(fid); rm(FM)

P <- J$metadata$parameters
ion <- if (identical(P$ionMode, "negative")) "neg" else "pos"
ppm <- as.numeric(P$ppm); rtTol <- as.numeric(P$rtTolerance); corThr <- as.numeric(P$correlationThreshold)
if (!isTRUE(ppm >= 1)) stop("ppm must be >= 1")
# confirm annotations by correlation: command-line flag > processing file (correlationFilter) > on
if (is.na(opt$corFilter)) opt$corFilter <- if (is.null(P$correlationFilter)) TRUE else isTRUE(P$correlationFilter)
rt_s <- if (identical(P$rtUnit, "seconds")) rt_in else rt_in * 60
samplesMeta <- as.data.frame(J$metadata$samples, stringsAsFactors = FALSE)
idsMeta <- J$metadata$identifiers
idsMeta <- if (length(idsMeta) && NROW(idsMeta)) as.data.frame(idsMeta, stringsAsFactors = FALSE) else data.frame(featureId = integer(0), column = character(0), identifier = character(0))
msg("%d features, %d samples · %s mode · %g ppm · RT tolerance %g s · correlation threshold %g · correlation filter %s",
    n, length(sampleNames), ion, ppm, rtTol, corThr, if (opt$corFilter) "on" else "off")

rules <- read.csv(opt$rules, stringsAsFactors = FALSE, na.strings = "")
AD <- rules[rules$group == "adduct" & rules$ion_mode == ion, ]
AD$main <- if ("main" %in% names(AD)) as.logical(AD$main) else
  AD$label %in% c("(M+H)+", "(M+H)+[-H2O]", "(M+Na)+", "[M+NH4]+", "(M+K)+", "[M-H]-", "[M-H-H2O]-", "[M+Cl]-", "[M+FA-H]-", "[M+CH3COO]-")
if (!any(AD$main)) stop("No main adducts for ", ion, " mode in ", opt$rules)
ISO <- rules[rules$group == "isotope", ]
ISF <- rules[rules$group == "in-source fragment", ]
NAD <- rules[rules$group == "neutral adduct", ]
msg("Rules: %d adducts (%s), %d isotopes, %d in-source fragments, %d neutral adducts",
    nrow(AD), ion, nrow(ISO), nrow(ISF), nrow(NAD))

# ---------------------------------------------------------------- intensities and correlations
nObs <- if (ncol(X)) rowSums(!is.na(X)) else rep(0L, n)
Z <- NULL
if (ncol(X) >= 3) {
  # log2 intensities, missing -> half the feature's minimum; rows scaled so that tcrossprod(Z) = Pearson r
  L <- log2(X)
  rmin <- suppressWarnings(apply(L, 1, min, na.rm = TRUE))
  miss <- which(is.na(L), arr.ind = TRUE)
  L[miss] <- rmin[miss[, 1]] - 1
  mu <- rowMeans(L); sdv <- sqrt(rowSums((L - mu)^2) / (ncol(L) - 1))
  usable <- nObs >= 3 & is.finite(sdv) & sdv > 0
  Z <- (L - mu) / (sdv * sqrt(ncol(L) - 1))
  Z[!usable, ] <- NA
  rm(L, miss)
}
pair_cor <- function(a, b) {
  if (is.null(Z) || !length(a)) return(rep(NA_real_, length(a)))
  out <- numeric(length(a)); ch <- split(seq_along(a), ceiling(seq_along(a) / 2e5))
  for (s in ch) out[s] <- rowSums(Z[a[s], , drop = FALSE] * Z[b[s], , drop = FALSE])
  out
}
useCorFilter <- opt$corFilter && !is.null(Z)
cor_ok <- function(r) if (useCorFilter) is.na(r) | r >= corThr else rep(TRUE, length(r))   # NA: too few values to judge
# median intensity ratio b / a over the samples where both are detected
ratio_med <- function(a, b) {
  if (!ncol(X) || !length(a)) return(rep(NA_real_, length(a)))
  R <- X[b, , drop = FALSE] / X[a, , drop = FALSE]
  suppressWarnings(apply(R, 1, median, na.rm = TRUE))
}

# ---------------------------------------------------------------- mass lookups (no all-pairs scan)
ok <- which(is.finite(mz) & mz > 0 & is.finite(rt_s))
om <- ok[order(mz[ok])]; mzs <- mz[om]
within_ppm <- function(obs, theo, ref) abs(obs - theo) <= ppm * 1e-6 * ref
err_ppm <- function(obs, theo, ref) (obs - theo) / ref * 1e6
# features whose m/z is mz[i] + delta (within ppm of the heavier ion) and that elute within rtTol of i
partners <- function(delta) {
  src <- ok; target <- mz[src] + delta
  tol <- ppm * 1e-6 * pmax(target, mz[src])
  lo <- findInterval(target - tol, mzs, left.open = TRUE) + 1L
  up <- findInterval(target + tol, mzs)
  cnt <- pmax(up - lo + 1L, 0L)
  if (!sum(cnt)) return(data.frame(a = integer(0), b = integer(0), err = numeric(0), drt = numeric(0)))
  a <- rep(src, cnt); b <- om[rep(lo, cnt) + sequence(cnt) - 1L]
  drt <- abs(rt_s[a] - rt_s[b])
  k <- which(drt <= rtTol & a != b)
  a <- a[k]; b <- b[k]
  data.frame(a = a, b = b, err = err_ppm(mz[b] - mz[a], delta, pmax(mz[a], mz[b])), drt = drt[k])
}

ann <- list(); grp <- list()     # collected annotation rows and group rows
add_ann <- function(df) ann[[length(ann) + 1]] <<- df
add_grp <- function(df) grp[[length(grp) + 1]] <<- df
# connected components (min-label propagation with pointer jumping), nodes 1..N
components <- function(N, from, to) {
  comp <- seq_len(N)
  if (!length(from)) return(comp)
  repeat {
    m <- pmin(comp[from], comp[to])
    mn <- tapply(c(m, m), c(from, to), min)
    idx <- as.integer(names(mn))
    new <- comp; new[idx] <- pmin(new[idx], mn)
    new <- new[new]; new <- new[new]
    if (identical(new, comp)) break
    comp <- new
  }
  comp
}

# ---------------------------------------------------------------- 1. isotopes
C13 <- ISO[grepl("^13C-12C", ISO$label), ]
isoCharge <- vector("list", n)                       # charges supported by 13C chains
isoPair <- character(0)                              # "a b" keys explained as 13C steps
m0Group <- character(0)                              # M+0 feature -> isotope group (z = 1)
isoHeavy <- integer(0); isoM0 <- integer(0)          # M+1, M+2, ... and M+0 peaks of the 13C chains
nIso <- 0L
for (k in seq_len(nrow(C13))) {
  z <- C13$charge[k]; step <- C13$mass[k] / z
  e <- partners(step)
  if (!nrow(e)) next
  e$r <- pair_cor(e$a, e$b)
  e <- e[cor_ok(e$r), ]
  if (ncol(X) && nrow(e)) {
    # each peak of the chain is smaller than the previous one (M+1 < M+0, M+2 < M+1, ...) and
    # M+1 / M+0 <= 1.3 x 1.1 % x (maximum number of carbons = neutral mass / 12)
    rat <- ratio_med(e$a, e$b)
    e <- e[is.na(rat) | (rat < 1 & rat <= pmax(0.05, 1.3 * 0.0107 * mz[e$a] * z / 12)), ]
  }
  if (!nrow(e)) next
  e <- e[order(abs(e$err)), ]
  e <- e[!duplicated(e$a), ]; e <- e[!duplicated(e$b), ]      # one successor / predecessor per peak
  succ <- setNames(e$b, e$a); eErr <- setNames(e$err, e$a); eR <- setNames(e$r, e$a)
  for (m0 in setdiff(e$a, e$b)) {
    chain <- m0; errs <- 0; rs <- 1; cur <- m0
    while (length(chain) <= opt$maxIso && !is.na(nx <- succ[as.character(cur)])) {
      errs <- c(errs, eErr[[as.character(cur)]]); rs <- c(rs, eR[[as.character(cur)]]); chain <- c(chain, nx); cur <- nx
    }
    nIso <- nIso + 1L; gid <- sprintf("ISO%06d", nIso)
    isoPair <- c(isoPair, paste(head(chain, -1), chain[-1]))
    isoHeavy <- c(isoHeavy, chain[-1]); isoM0 <- c(isoM0, m0)
    for (f in chain) isoCharge[[f]] <- unique(c(isoCharge[[f]], z))
    if (z == 1) m0Group[as.character(m0)] <- gid
    add_ann(data.frame(featureId = fid[chain], group_id = gid, group_type = "isotope",
                       role = paste0("M+", seq_along(chain) - 1), rule_id = C13$rule_id[k], rule_label = C13$label[k],
                       reference_feature = fid[m0], charge = z, mass_error_ppm = round(errs, 2),
                       rt_diff_s = round(abs(rt_s[chain] - rt_s[m0]), 3), correlation = round(rs, 3), stringsAsFactors = FALSE))
    add_grp(data.frame(group_id = gid, group_type = "isotope", reference_feature = fid[m0], charge = z,
                       neutral_mass = NA_real_, label = sprintf("13C isotopes (z=%d)", z),
                       n_features = length(chain), stringsAsFactors = FALSE))
  }
}
# other isotopes (pairs with the M+0): 34S, 37Cl, 18O, 13C2, 15N, 2H, ...  (charge 1, heavier peak smaller)
OTH <- ISO[!grepl("^13C-12C", ISO$label), ]
for (k in seq_len(nrow(OTH))) {
  e <- partners(OTH$mass[k] / OTH$charge[k])
  if (!nrow(e)) next
  e <- e[!paste(e$a, e$b) %in% isoPair, ]
  if (!nrow(e)) next
  e$r <- pair_cor(e$a, e$b); e <- e[cor_ok(e$r), ]
  if (ncol(X) && nrow(e)) { rat <- ratio_med(e$a, e$b); e <- e[is.na(rat) | rat < 1, ] }
  for (q in seq_len(nrow(e))) {
    m0 <- e$a[q]; f <- e$b[q]
    gid <- m0Group[as.character(m0)]
    if (is.na(gid)) {
      nIso <- nIso + 1L; gid <- sprintf("ISO%06d", nIso); m0Group[as.character(m0)] <- gid
      add_ann(data.frame(featureId = fid[m0], group_id = gid, group_type = "isotope", role = "M+0", rule_id = OTH$rule_id[k],
                         rule_label = OTH$label[k], reference_feature = fid[m0], charge = 1L, mass_error_ppm = 0, rt_diff_s = 0,
                         correlation = 1, stringsAsFactors = FALSE))
      add_grp(data.frame(group_id = gid, group_type = "isotope", reference_feature = fid[m0], charge = 1L, neutral_mass = NA_real_,
                         label = "isotopes", n_features = 1L, stringsAsFactors = FALSE))
    }
    add_ann(data.frame(featureId = fid[f], group_id = gid, group_type = "isotope",
                       role = sprintf("M+%d (%s)", round(OTH$mass[k]), sub("-.*", "", OTH$label[k])),
                       rule_id = OTH$rule_id[k], rule_label = OTH$label[k], reference_feature = fid[m0], charge = OTH$charge[k],
                       mass_error_ppm = round(e$err[q], 2), rt_diff_s = round(e$drt[q], 3),
                       correlation = round(e$r[q], 3), stringsAsFactors = FALSE))
  }
}
msg("Isotopes: %d groups", nIso)

# ---------------------------------------------------------------- 2. adducts (neutral masses)
# neutral mass of every feature under every adduct rule: M = (mz * charge - mass) / nmol
# Isotope chains are one ion: only their M+0 (and features outside chains) take adduct roles.
heavyOnly <- setdiff(isoHeavy, isoM0)
nA <- nrow(AD)
okA <- setdiff(ok, heavyOnly)
node_f <- rep(okA, nA); node_a <- rep(seq_len(nA), each = length(okA))
node_M <- (mz[node_f] * AD$charge[node_a] - AD$mass[node_a]) / AD$nmol[node_a]
keep <- node_M > 20
# a feature whose charge is known from its isotopes only takes adducts of that charge
kz <- rep(TRUE, length(node_f))
known <- which(lengths(isoCharge) > 0)
if (length(known)) { s <- which(node_f %in% known); kz[s] <- mapply(function(f, z) z %in% isoCharge[[f]], node_f[s], AD$charge[node_a[s]]) }
keep <- keep & kz
node_f <- node_f[keep]; node_a <- node_a[keep]; node_M <- node_M[keep]
oN <- order(node_M); node_f <- node_f[oN]; node_a <- node_a[oN]; node_M <- node_M[oN]
isMain <- AD$main[node_a]
upper <- findInterval(node_M * (1 + ppm * 1e-6), node_M)          # same neutral mass, scanning forward
cnt <- pmax(upper - seq_along(node_M), 0L)
pa <- rep(seq_along(node_M), cnt); pb <- pa + sequence(cnt)
s <- which(node_f[pa] != node_f[pb] & node_a[pa] != node_a[pb] & (isMain[pa] | isMain[pb]) &    # never two supporting adducts
           abs(rt_s[node_f[pa]] - rt_s[node_f[pb]]) <= rtTol &
           !paste(node_f[pa], node_f[pb]) %in% isoPair & !paste(node_f[pb], node_f[pa]) %in% isoPair)   # not two peaks of one isotope chain
pa <- pa[s]; pb <- pb[s]
pr <- pair_cor(node_f[pa], node_f[pb]); s <- cor_ok(pr); pa <- pa[s]; pb <- pb[s]; pr <- pr[s]
# A neutral mass is found only by main adducts (single molecule, charge 1: [M+H]+, [M+Na]+, ...);
# dimers, trimers, multiply charged ions and the other adducts only support it.
#  a. anchors: sets of >= 2 features linked by main adducts (main-main links), best supported first
#     (number of features, summed adduct frequency, mean correlation). A set is accepted when >= 2 of
#     its features are not yet in an accepted neutral mass (its own anchors); features already used
#     may join it as a second role (e.g. the [M+H]+ of one molecule that is also the [M+H-H2O]+ of
#     another).
#  b. a single main adduct with supporting adducts (e.g. [M+H]+ and [2M+H]+): accepted when all its
#     features are still unused.
#  c. supporting adducts are attached to the accepted neutral masses through a link with one of their
#     main adducts; each feature supports at most one neutral mass (best correlation), and only a
#     feature that is not yet in another neutral mass.
fr <- ifelse(is.na(AD$freq), 0, AD$freq)
rr <- function(x) { x <- x[is.finite(x)]; if (length(x)) mean(x) else 0 }
taken <- logical(n); G <- list()                     # accepted neutral masses: vectors of node indices
mm <- isMain[pa] & isMain[pb]
nAnchorSets <- 0L
if (any(mm)) {
  used <- sort(unique(c(pa[mm], pb[mm])))
  cp <- components(length(used), match(pa[mm], used), match(pb[mm], used))
  cand <- Filter(function(nd) length(unique(node_f[nd])) >= 2, lapply(split(seq_along(used), cp), function(cc) used[cc]))
  nAnchorSets <- length(cand)
  if (length(cand)) {
    eR <- split(pr[mm], cp[match(pa[mm], used)])
    sc <- t(vapply(seq_along(cand), function(i) { nd <- cand[[i]]
      c(nF = length(unique(node_f[nd])), freq = sum(fr[node_a[nd]]), r = rr(eR[[as.character(cp[match(nd[1], used)])]])) }, numeric(3)))
    for (i in order(-sc[, "nF"], -sc[, "freq"], -sc[, "r"])) {
      nd <- cand[[i]]; f <- node_f[nd]
      if (length(unique(f[!taken[f]])) < 2) next
      taken[f] <- TRUE; G[[length(G) + 1]] <- nd
    }
  }
}
nA1 <- length(G)
ms <- which(!mm)                                     # main-support links
mainEnd <- ifelse(isMain[pa[ms]], pa[ms], pb[ms]); supEnd <- ifelse(isMain[pa[ms]], pb[ms], pa[ms]); supR <- pr[ms]
if (length(ms)) {
  bm <- split(seq_along(ms), mainEnd)
  sc <- vapply(bm, function(k) c(length(unique(node_f[supEnd[k]])) + rr(supR[k])), 0)
  for (m in names(sort(-sc))) {
    k <- bm[[m]]; m <- as.integer(m); f <- c(node_f[m], node_f[supEnd[k]])
    if (any(taken[f])) next
    k <- k[order(-ifelse(is.finite(supR[k]), supR[k], -1))]; k <- k[!duplicated(node_f[supEnd[k]])]   # one adduct per feature
    taken[f] <- TRUE; G[[length(G) + 1]] <- c(m, supEnd[k])
  }
}
nA2 <- length(G) - nA1
nodeG <- integer(length(node_M)); for (g in seq_along(G)) nodeG[G[[g]]] <- g
if (length(ms)) {
  k <- which(nodeG[mainEnd] > 0 & !taken[node_f[supEnd]])
  k <- k[order(-ifelse(is.finite(supR[k]), supR[k], -1))]
  k <- k[!duplicated(node_f[supEnd[k]])]             # one neutral mass per supporting feature
  for (q in k) G[[nodeG[mainEnd[q]]]] <- c(G[[nodeG[mainEnd[q]]]], supEnd[q])
  taken[node_f[supEnd[k]]] <- TRUE
}
nAdd <- 0L
for (nd in G) {
  f <- node_f[nd]; a <- node_a[nd]; M <- node_M[nd]; Mg <- median(M[AD$main[a]])
  nAdd <- nAdd + 1L; gid <- sprintf("ADD%06d", nAdd)
  ref <- f[which.max(ifelse(AD$main[a], 1e6, 0) + fr[a])]
  add_ann(data.frame(featureId = fid[f], group_id = gid, group_type = "adduct", role = AD$label[a],
                     rule_id = AD$rule_id[a], rule_label = AD$label[a], reference_feature = fid[ref], charge = AD$charge[a],
                     mass_error_ppm = round(err_ppm(M, Mg, Mg), 2), rt_diff_s = round(abs(rt_s[f] - rt_s[ref]), 3),
                     correlation = round(ifelse(f == ref, 1, pair_cor(rep(ref, length(f)), f)), 3), stringsAsFactors = FALSE))
  add_grp(data.frame(group_id = gid, group_type = "adduct", reference_feature = fid[ref], charge = NA_integer_,
                     neutral_mass = round(Mg, 5), label = paste(unique(AD$label[a][order(!AD$main[a], -fr[a])]), collapse = " + "),
                     n_features = length(unique(f)), stringsAsFactors = FALSE))
}
msg("Adducts: %d neutral masses (%d from %d sets of main adducts, %d from one main adduct + supporting adducts)",
    nAdd, nA1, nAnchorSets, nA2)

# ---------------------------------------------------------------- 3-4. in-source fragments and neutral adducts
# fragment = precursor - loss ; cluster = base + neutral   (charge 1)
diff_groups <- function(RU, type, prefix, refRole, memberRole, refIsHeavy) {
  hits <- list()
  for (k in seq_len(nrow(RU))) {
    e <- partners(RU$mass[k])                       # b = a + mass
    if (!nrow(e)) next
    e <- e[!paste(e$a, e$b) %in% isoPair, ]
    if (!nrow(e)) next
    e$r <- pair_cor(e$a, e$b); e <- e[cor_ok(e$r), ]
    if (nrow(e)) hits[[length(hits) + 1]] <- cbind(e, k = k)
  }
  if (!length(hits)) return(0L)
  h <- do.call(rbind, hits)
  h$ref <- if (refIsHeavy) h$b else h$a
  h$mem <- if (refIsHeavy) h$a else h$b
  ng <- 0L
  for (hh in split(h, h$ref)) {
    ref <- hh$ref[1]
    ng <- ng + 1L; gid <- sprintf("%s%06d", prefix, ng)
    add_ann(data.frame(featureId = c(fid[ref], fid[hh$mem]), group_id = gid, group_type = type,
                       role = c(refRole, sprintf(memberRole, RU$label[hh$k])),
                       rule_id = c(NA, RU$rule_id[hh$k]), rule_label = c(NA, RU$label[hh$k]), reference_feature = fid[ref],
                       charge = 1L, mass_error_ppm = c(0, round(hh$err, 2)), rt_diff_s = c(0, round(hh$drt, 3)),
                       correlation = c(1, round(hh$r, 3)), stringsAsFactors = FALSE))
    add_grp(data.frame(group_id = gid, group_type = type, reference_feature = fid[ref], charge = 1L, neutral_mass = NA_real_,
                       label = paste(unique(RU$label[hh$k]), collapse = ", "), n_features = 1L + length(unique(hh$mem)),
                       stringsAsFactors = FALSE))
  }
  ng
}
nIsf <- diff_groups(ISF, "in-source fragment", "ISF", "precursor", "fragment (-%s)", TRUE)
msg("In-source fragments: %d precursor groups", nIsf)
nNad <- diff_groups(NAD, "neutral adduct", "NAD", "base ion", "cluster (+%s)", FALSE)
msg("Neutral adducts: %d base-ion groups", nNad)

annotations <- if (length(ann)) do.call(rbind, ann) else
  data.frame(featureId = integer(0), group_id = character(0), group_type = character(0), role = character(0),
             rule_id = character(0), rule_label = character(0), reference_feature = integer(0), charge = integer(0),
             mass_error_ppm = numeric(0), rt_diff_s = numeric(0), correlation = numeric(0))
groups <- if (length(grp)) do.call(rbind, grp) else
  data.frame(group_id = character(0), group_type = character(0), reference_feature = integer(0), charge = integer(0),
             neutral_mass = numeric(0), label = character(0), n_features = integer(0))
rownames(annotations) <- NULL; rownames(groups) <- NULL

# ---------------------------------------------------------------- 5. correlations (sparse, RT not used)
corr <- data.frame(featureId_i = integer(0), featureId_j = integer(0), r = numeric(0))
if (opt$cor && !is.null(Z)) {
  use <- which(!is.na(Z[, 1]))
  Zu <- Z[use, , drop = FALSE]; nu <- length(use)
  blk <- max(200L, floor(2e7 / max(nu, 1)))          # ~160 MB per block
  ii <- list(); jj <- list(); rr <- list()
  for (st in seq(1L, nu, by = blk)) {
    en <- min(nu, st + blk - 1L)
    B <- tcrossprod(Zu[st:en, , drop = FALSE], Zu[st:nu, , drop = FALSE])
    w <- which(B >= corThr, arr.ind = TRUE)
    w <- w[w[, 1] < w[, 2], , drop = FALSE]          # upper triangle (row and column blocks both start at st)
    if (nrow(w)) {
      ii[[length(ii) + 1]] <- use[st - 1L + w[, 1]]; jj[[length(jj) + 1]] <- use[st - 1L + w[, 2]]
      rr[[length(rr) + 1]] <- B[w]
    }
    rm(B, w)
  }
  if (length(ii)) corr <- data.frame(featureId_i = fid[unlist(ii)], featureId_j = fid[unlist(jj)], r = round(unlist(rr), 4))
  msg("Correlations: %s pairs with r >= %g among %d features (%d without enough values)",
      format(nrow(corr), big.mark = ","), corThr, nu, n - nu)
} else msg("Correlations: skipped (%s)", if (!opt$cor) "--no-correlations" else "fewer than 3 sample columns")

# ---------------------------------------------------------------- 6. fold change and p-value
st <- P$statistics
log2fc <- rep(NA_real_, n); pval <- rep(NA_real_, n); statNote <- ""
if (identical(st$source, "classes")) {
  cls <- setNames(samplesMeta$class, samplesMeta$sample)
  ia <- which(cls[sampleNames] %in% st$groupA); ib <- which(cls[sampleNames] %in% st$groupB)
  if (length(ia) < 2 || length(ib) < 2) stop("Each class needs at least 2 samples")
  XA <- X[, ia, drop = FALSE]; XB <- X[, ib, drop = FALSE]
  log2fc <- suppressWarnings(log2(rowMeans(XA, na.rm = TRUE) / rowMeans(XB, na.rm = TRUE)))
  LA <- log2(XA); LB <- log2(XB)
  nAo <- rowSums(!is.na(LA)); nBo <- rowSums(!is.na(LB))
  mA <- rowMeans(LA, na.rm = TRUE); mB <- rowMeans(LB, na.rm = TRUE)
  vA <- rowSums((LA - mA)^2, na.rm = TRUE) / (nAo - 1); vB <- rowSums((LB - mB)^2, na.rm = TRUE) / (nBo - 1)
  se2 <- vA / nAo + vB / nBo
  tt <- (mA - mB) / sqrt(se2)
  df <- se2^2 / ((vA / nAo)^2 / (nAo - 1) + (vB / nBo)^2 / (nBo - 1))
  pval <- 2 * pt(-abs(tt), df)
  pval[nAo < 2 | nBo < 2 | !is.finite(se2) | se2 <= 0] <- NA
  log2fc[!is.finite(log2fc)] <- NA
  statNote <- sprintf("Welch t-test on log2 intensities, %s (A, n=%d) vs %s (B, n=%d); log2 fold change = log2(mean A / mean B)",
                      st$groupA, length(ia), st$groupB, length(ib))
} else {
  f <- fc_in[is.finite(fc_in)]
  if (length(f) && all(f > 0)) { log2fc <- log2(fc_in); statNote <- "fold change from the input (ratios, log2-transformed)" }
  else { log2fc <- fc_in; statNote <- "fold change from the input (already log2)" }
  pval <- p_in
}
qval <- p.adjust(pval, "BH")
msg("Statistics: %s · %d features with p < 0.05", statNote, sum(pval < 0.05, na.rm = TRUE))

# ---------------------------------------------------------------- feature table (one row per feature)
collapse <- function(x) { x <- unique(x[!is.na(x) & x != ""]); if (length(x)) paste(x, collapse = ";") else "" }
ids <- tapply(as.character(idsMeta$identifier), factor(idsMeta$featureId, levels = fid), collapse)
ids <- as.character(ids); ids[is.na(ids)] <- ""
names(ids) <- as.character(fid)
fk <- as.character(fid)
A <- annotations; A$fk <- factor(as.character(A$featureId), levels = fk)
agg <- function(rows, what) { v <- tapply(as.character(A[[what]][rows]), A$fk[rows], collapse); v <- as.character(v); v[is.na(v)] <- ""; v }
isoR <- A$group_type == "isotope"; addR <- A$group_type == "adduct"
isfR <- A$group_type == "in-source fragment" & A$role != "precursor"; nadR <- A$group_type == "neutral adduct" & A$role != "base ion"
ncor <- if (nrow(corr)) tabulate(match(c(corr$featureId_i, corr$featureId_j), fid), n) else rep(0L, n)
features <- data.frame(
  featureId = fid, mz = mz, rt = rt_in, rt_s = round(rt_s, 3),
  charge = vapply(isoCharge, function(z) if (length(z)) paste(sort(z), collapse = ";") else "", ""),
  isotope = agg(isoR, "role"), isotope_groups = agg(isoR, "group_id"),
  adducts = agg(addR, "role"), adduct_groups = agg(addR, "group_id"),
  in_source_fragment = as.vector(table(A$fk[isfR])) > 0, isf_precursors = agg(isfR, "reference_feature"),
  neutral_adduct_of = agg(nadR, "reference_feature"),
  n_annotation_groups = as.vector(tapply(A$group_id[!isoR], A$fk[!isoR], function(x) length(unique(x)))),
  identifiers = ids[fk],
  log2FC = round(log2fc, 4), pValue = signif(pval, 4), qValue = signif(qval, 4),
  n_samples_detected = nObs, n_correlated = ncor,
  mean_intensity = if (ncol(X)) signif(suppressWarnings(rowMeans(X, na.rm = TRUE)), 5) else NA_real_, stringsAsFactors = FALSE)
features$mean_intensity[!is.finite(features$mean_intensity)] <- NA
features$n_annotation_groups[is.na(features$n_annotation_groups)] <- 0L
# isotope chains describe one ion (M+0, M+1, ...) and are not counted as annotation groups
features$multiple_annotations <- features$n_annotation_groups >= 2
msg("Features in 2 or more annotation groups (adduct, in-source fragment, neutral adduct; isotopes not counted): %d",
    sum(features$multiple_annotations))
nAddRoles <- as.vector(table(A$fk[addR]))
msg("Features with an adduct role: %d · with 2 or more adduct roles: %d", sum(nAddRoles > 0), sum(nAddRoles > 1))
rownames(features) <- NULL

# group-level members, RT, identifiers and mean correlation to the reference feature
if (nrow(groups)) {
  gk <- factor(A$group_id, levels = groups$group_id)
  groups$features <- as.character(tapply(A$featureId, gk, function(x) paste(unique(x), collapse = ";")))
  groups$n_features <- as.vector(tapply(A$featureId, gk, function(x) length(unique(x))))
  groups$rt_s <- as.vector(tapply(A$featureId, gk, function(x) round(mean(rt_s[match(unique(x), fid)]), 3)))
  groups$identifiers <- as.character(tapply(A$featureId, gk, function(x) collapse(unlist(strsplit(ids[as.character(unique(x))], ";")))))
  nonref <- A$featureId != A$reference_feature
  mc <- tapply(A$correlation[nonref], gk[nonref], function(x) if (any(is.finite(x))) round(mean(x, na.rm = TRUE), 3) else NA_real_)
  groups$mean_correlation <- as.vector(mc)
}

# ---------------------------------------------------------------- write
params <- c(P, list(rulesFile = basename(opt$rules), nRules = nrow(rules), statisticsNote = statNote,
                    annotationCorrelationFilter = useCorFilter,
                    correlationMethod = "Pearson on log2 intensities; missing values set to half the feature minimum; features with < 3 detected values excluded",
                    massDifferenceTolerance = "ppm relative to the heavier m/z", annotatedAt = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")))
out <- list(format = "featbio-feature-annotation", formatVersion = 1, parameters = params,
            counts = list(features = n, isotopeGroups = nIso, adductGroups = nAdd, inSourceFragmentGroups = nIsf,
                          neutralAdductGroups = nNad, annotations = nrow(annotations), correlations = nrow(corr)),
            files = list(correlations = basename(paste0(opt$out, "_correlations.csv")),
                         correlationsMatrix = if (nrow(corr)) basename(paste0(opt$out, "_correlations.rds")) else NULL),
            features = features, groups = groups, annotations = annotations)
jf <- paste0(opt$out, "_annotation.json")
write_json(out, jf, dataframe = "columns", auto_unbox = TRUE, digits = NA, na = "null")
write.csv(features, paste0(opt$out, "_features.csv"), row.names = FALSE, na = "")
write.csv(annotations, paste0(opt$out, "_annotations.csv"), row.names = FALSE, na = "")
write.csv(groups, paste0(opt$out, "_groups.csv"), row.names = FALSE, na = "")
write.csv(corr, paste0(opt$out, "_correlations.csv"), row.names = FALSE)
if (nrow(corr)) {
  S <- sparseMatrix(i = match(corr$featureId_i, fid), j = match(corr$featureId_j, fid), x = corr$r, dims = c(n, n),
                    symmetric = TRUE, dimnames = list(fk, fk))
  saveRDS(S, paste0(opt$out, "_correlations.rds"))
}
msg("Wrote %s (+ _features/_annotations/_groups/_correlations .csv%s)", jf, if (nrow(corr)) ", _correlations.rds" else "")
