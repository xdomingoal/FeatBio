#!/usr/bin/env Rscript
# Build annotation_rules.csv from two sources:
#   - the adduct table below    : adduct ions (name, molecules, charge, mode, atoms added and lost, frequency in %)
#   - nash2024_differences.csv  : mass differences between features of the same molecule
#                                 (isotopes, in-source fragments, neutral adducts)
#
# Usage: Rscript feature_annotation/build_annotation_rules.R [nash2024_differences.csv] [output.csv]
# Defaults: "Dropped data (by User)/nash2024_differences.csv", output annotation_rules.csv
#
# Notes:
#   - every mass is computed from exact monoisotopic atomic masses and the electron mass, so all rules use the same
#     constants.
#   - multiply charged adducts that are common in LC-MS (and in MZmine-style
#     inputs such as the sample file) are added: [M+2H]2+, [M+3H]3+, [M+H+Na]2+, [M+H+NH4]2+,
#     [M+H+K]2+, [M-3H]3-. (Acetonitrile is not added as an adduct: Nash already has it as a
#     neutral adduct, which would duplicate every [M+H]+ / [M+ACN+H]+ pair.)
#   - an in-source fragment that Nash lacks is added at the end: loss of formic acid (CH2O2), so that a pair 46.005 apart
#     can be both a +formic acid cluster and a -HCOOH fragment.
#   - main adducts (column main = TRUE): the single-molecule, singly charged ions that can define a
#     neutral mass on their own: (M+H)+, (M+H)+[-H2O], (M+Na)+, [M+NH4]+, (M+K)+ in positive mode and
#     [M-H]-, [M-H-H2O]-, [M+Cl]-, [M+FA-H]-, [M+CH3COO]- in negative mode. The other adducts (dimers,
#     trimers, multiply charged ions, other losses and cation exchanges) only support a neutral mass
#     that main adducts have found. Edit the column to change the set.
#   - Nash's isotope differences are kept as they are (13C-12C for charges 1-5 builds the M+0, M+1, ...
#     chains; the others are pairwise isotopes such as 34S or 37Cl). In-source fragments and neutral
#     adducts only have a formula: their mass is computed here.

args <- commandArgs(trailingOnly = TRUE)
script_path <- gsub("~\\+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))  # R writes spaces as ~+~
here <- tryCatch(dirname(normalizePath(script_path)),
                 error = function(e) "r")
root <- normalizePath(file.path(here, ".."))
nash_file <- if (length(args) >= 1) args[1] else file.path(root, "Dropped data (by User)", "nash2024_differences.csv")
out_file  <- if (length(args) >= 2) args[2] else file.path(here, "annotation_rules.csv")

# ---- exact masses (IUPAC / NIST, most abundant isotope) ----
MASS <- c(H = 1.00782503207, C = 12, N = 14.0030740048, O = 15.99491461956, P = 30.97376163,
          S = 31.97207100, Cl = 34.96885268, Na = 22.9897692809, K = 38.96370668, Ca = 39.96259098,
          Fe = 55.9349375, Li = 7.01600455, Mg = 23.9850417)
ELECTRON <- 0.00054857990946

formula_mass <- function(f) {
  if (is.na(f) || f == "") return(0)
  m <- gregexpr("([A-Z][a-z]?)([0-9]*)", f)[[1]]
  parts <- regmatches(f, list(m))[[1]]
  tot <- 0
  for (p in parts) {
    el <- sub("[0-9]+$", "", p); n <- sub("^[A-Za-z]+", "", p)
    if (!el %in% names(MASS)) stop("Unknown element ", el, " in formula ", f)
    tot <- tot + MASS[[el]] * (if (n == "") 1 else as.numeric(n))
  }
  # check the whole formula was consumed
  if (paste(parts, collapse = "") != f) stop("Cannot parse formula ", f)
  tot
}

# ---- adducts: composition (added and lost atoms) and frequency ----
# ion m/z = (nmol * M + mass) / charge, with mass = added - lost -/+ charge * electron
ad <- read.table(text = "
name|nmol|charge|mode|add|loss|freq
(M+H)+|1|1|pos|H||54
(M+H)+[-H2O]|1|1|pos|H|H2O|18
[M+NH4]+|1|1|pos|NH4||0.29
(M+K)+|1|1|pos|K||0.32
(M+K)+[-H2O]|1|1|pos|K|H2O|0
[M+H-NH3]+|1|1|pos|H|NH3|2.6
[M-H+2Na]+|1|1|pos|Na2|H|1.29
[M-2H+3Na]+|1|1|pos|Na3|H2|0.54
(M+Na)+|1|1|pos|Na||11
(M+Na)+[-H2O]|1|1|pos|Na|H2O|0
(M+Na)+[-H4O2]|1|1|pos|Na|H4O2|0
[M+H-OH]+|1|1|pos|H|OH|0.03
[M-CO2H+H]+|1|1|pos|H|CHO2|0
(2M+H)+|2|1|pos|H||6
(2M+H)+[-H2O]|2|1|pos|H|H2O|0
(2M+K)+|2|1|pos|K||0
(2M+K)+[-H2O]|2|1|pos|K|H2O|0
(2M+Na)+|2|1|pos|Na||0
(2M+Na)+[-H2O]|2|1|pos|Na|H2O|0.12
[3M+H]+|3|1|pos|H||0
(3M+H)+[-H2O]|3|1|pos|H|H2O|0
(3M+K)+|3|1|pos|K||0
(3M+K)+[-H2O]|3|1|pos|K|H2O|0
(3M+Na)+|3|1|pos|Na||0
(3M+Na)+[-H2O]|3|1|pos|Na|H2O|0
[M-H]-|1|1|neg||H|67.3
[M-H-H2O]-|1|1|neg||H3O|15.14
[M-H+H2O]-|1|1|neg|H2O|H|0.73
[M+FA-H]-|1|1|neg|CH2O2|H|0
[M+Cl]-|1|1|neg|Cl||0
[M+CH3COO]-|1|1|neg|C2H3O2||0
[M-H-NH3]-|1|1|neg||NH4|1.12
[M-2H]2-|1|2|neg||H2|0
[M+Na-2H]-|1|1|neg|Na|H2|0.05
[M+K-2H]-|1|1|neg|K|H2|0.05
[2M-H]-|2|1|neg||H|10.5
[3M-H]-|3|1|neg||H|1
", sep = "|", header = TRUE, stringsAsFactors = FALSE, na.strings = "", quote = "", comment.char = "")
ad$add[is.na(ad$add)] <- ""; ad$loss[is.na(ad$loss)] <- ""

ad$massdiff_source <- NA; ad$source <- "adduct table"; ad$note <- ""

extra <- read.table(text = "
name|nmol|charge|mode|add|loss
[M+2H]2+|1|2|pos|H2|
[M+3H]3+|1|3|pos|H3|
[M+H+Na]2+|1|2|pos|HNa|
[M+H+NH4]2+|1|2|pos|NH5|
[M+H+K]2+|1|2|pos|HK|
[M-3H]3-|1|3|neg||H3
", sep = "|", header = TRUE, stringsAsFactors = FALSE, na.strings = "", quote = "", comment.char = "")
extra$add[is.na(extra$add)] <- ""; extra$loss[is.na(extra$loss)] <- ""
extra$freq <- NA; extra$massdiff_source <- NA; extra$source <- "added"; extra$note <- "common multiply charged / solvent adduct"
ad <- rbind(ad, extra)
ad$mass <- mapply(function(a, l, z, mode) formula_mass(a) - formula_mass(l) + (if (mode == "pos") -z else z) * ELECTRON,
                  ad$add, ad$loss, ad$charge, ad$mode)
ad$formula <- ifelse(ad$loss == "", paste0("+", ad$add), ifelse(ad$add == "", paste0("-", ad$loss), paste0("+", ad$add, " -", ad$loss)))

MAIN <- c("(M+H)+", "(M+H)+[-H2O]", "(M+Na)+", "[M+NH4]+", "(M+K)+",
          "[M-H]-", "[M-H-H2O]-", "[M+Cl]-", "[M+FA-H]-", "[M+CH3COO]-")
stopifnot(all(MAIN %in% ad$name))
adducts <- data.frame(group = "adduct", label = ad$name, main = ad$name %in% MAIN, ion_mode = ad$mode, nmol = ad$nmol, charge = ad$charge,
                      mass = ad$mass, formula = ad$formula, freq = ad$freq, massdiff_source = ad$massdiff_source,
                      source = ad$source, note = ad$note, stringsAsFactors = FALSE)

# ---- differences (Nash 2024) ----
nd <- read.csv(nash_file, stringsAsFactors = FALSE, na.strings = "")
nd$mass <- ifelse(!is.na(nd$delta), nd$delta, vapply(nd$formula, formula_mass, 0))
grp <- c("isotope" = "isotope", "in-source fragment" = "in-source fragment", "neutral adduct" = "neutral adduct")
diffs <- data.frame(group = grp[nd$class], label = nd$label, main = FALSE, ion_mode = "both", nmol = 1, charge = nd$charge,
                    mass = nd$mass, formula = ifelse(is.na(nd$formula), "", nd$formula), freq = NA,
                    massdiff_source = nd$delta, source = "nash2024_differences",
                    note = ifelse(nd$class == "isotope" & grepl("^13C-12C", nd$label), "13C chain (M+0, M+1, M+2, ...)",
                           ifelse(nd$class == "in-source fragment", "neutral loss: fragment = precursor - mass",
                           ifelse(nd$class == "neutral adduct", "cluster: feature = base + mass", "isotope pair"))),
                    stringsAsFactors = FALSE)

# in-source losses that Nash lacks. Loss of formic acid (HCOOH, e.g. amino acids [M+H-HCOOH]+): Nash only has formic acid
# as a neutral adduct, so a precursor / fragment pair 46.005 apart could only be read as a +formic acid cluster. With this
# rule both readings are kept. Appended at the end so the rule ids of the sources do not change.
added_diffs <- data.frame(group = "in-source fragment", label = "CH2O2", main = FALSE, ion_mode = "both", nmol = 1, charge = 1,
                          mass = formula_mass("CH2O2"), formula = "CH2O2", freq = NA, massdiff_source = NA, source = "added",
                          note = "neutral loss of formic acid (HCOOH): fragment = precursor - mass", stringsAsFactors = FALSE)

rules <- rbind(adducts, diffs, added_diffs)
rules <- cbind(rule_id = sprintf("R%03d", seq_len(nrow(rules))), rules)
rules$mass <- round(rules$mass, 7)
write.csv(rules, out_file, row.names = FALSE, na = "")
cat(sprintf("Wrote %d rules to %s (%d adducts, %d isotopes, %d in-source fragments, %d neutral adducts)\n",
            nrow(rules), out_file, sum(rules$group == "adduct"), sum(rules$group == "isotope"),
            sum(rules$group == "in-source fragment"), sum(rules$group == "neutral adduct")))
