# ==============================================================================
# set3/22_region_f4_geno.R -- pairwise region f4 straight from genotypes
#
# f4(Mbuti, TARGET; A, B) for every pair of medieval Polish regions, computed
# from the set-3 PLINK fileset one quadruple at a time, so each statistic uses
# every SNP covered in all four populations (true "allsnps"). This replaces the
# two cache-based variants of test B in 21_region_tests.R:
#   maxmiss=0 cache  -- one joint mask over ALL labels, sparse regions dropped
#   ALLSNPS=1 cache  -- maxmiss=1, each f2 pair on its own SNP set (biased)
# Regions below MIN_REGION_N are included and marked, not dropped.
#
# Usage:  Rscript aadr/set3/22_region_f4_geno.R <merged_prefix> <aadr_prefix> [target]
# Output: <run_dir>/set3/22_f4pairs_geno_<target>.tsv
# ==============================================================================
suppressPackageStartupMessages(library(admixtools))
options(width = 220)
here <- dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "regions.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 22_region_f4_geno.R <merged_prefix> <aadr_prefix> [target]")
target <- if (length(args) >= 3) args[3] else "PW"
out <- file.path(dirname(args[1]), "set3")
prefix <- file.path(out, paste0("set3_", target))
for (e in c(".bed", ".bim", ".fam")) if (!file.exists(paste0(prefix, e)))
  stop("missing ", prefix, e, " -- run 20_build_f2.R first")
fam  <- read.table(paste0(prefix, ".fam"), stringsAsFactors = FALSE)
n_by <- table(fam[[1]])
for (p in c("Mbuti", target)) if (!p %in% names(n_by)) stop("label not in fileset: ", p)
regs <- names(REGIONS)[names(REGIONS) %in% names(n_by)]
if (length(regs) < 2) stop("fewer than two regions in ", prefix, ".fam")
pairs <- combn(regs, 2, simplify = FALSE)

cat("================================================================================\n")
cat(sprintf("  SET 3 / 22: f4(Mbuti, %s; A, B) from genotypes, per-quadruple SNPs\n", target))
cat("================================================================================\n")
cat(sprintf("  regions: %s\n  %d pairs\n\n", paste(sprintf("%s(%d)", regs, as.integer(n_by[regs])), collapse = ", "),
            length(pairs)))

B <- do.call(rbind, lapply(seq_along(pairs), function(i) {
  pr <- pairs[[i]]
  r <- as.data.frame(suppressWarnings(suppressMessages(
         f4(prefix, "Mbuti", target, pr[1], pr[2], allsnps = TRUE, verbose = FALSE))))
  if (nrow(r) != 1) stop("f4 returned ", nrow(r), " rows for ", paste(pr, collapse = " / "))
  if (i %% 6 == 0) cat(sprintf("  %d/%d pairs\n", i, length(pairs)))
  data.frame(A = pr[1], B = pr[2], nA = as.integer(n_by[pr[1]]), nB = as.integer(n_by[pr[2]]),
             f4 = r$est, se = r$se, z = r$z, snps = if ("n" %in% names(r)) r$n else NA,
             closer = ifelse(r$z <= -2, pr[1], ifelse(r$z >= 2, pr[2], "")),
             small = any(n_by[pr] < MIN_REGION_N))
}))
score <- sapply(regs, function(r) sum(B$closer == r) -
                  sum(B$closer != "" & (B$A == r | B$B == r) & B$closer != r))
B <- B[order(B$z), ]
cat(sprintf("\n--- pairs with |z| >= 2: %d of %d (|z| >= 3: %d); expected by chance at |z| >= 2: %.1f ---\n",
            sum(abs(B$z) >= 2), nrow(B), sum(abs(B$z) >= 3), 0.0455 * nrow(B)))
print(transform(B, f4 = signif(f4, 3), se = signif(se, 3), z = round(z, 2)), row.names = FALSE)
cat("\n  per-region score (pairs closer - pairs farther, |z| >= 2):\n")
print(sort(score, decreasing = TRUE))
f <- file.path(out, sprintf("22_f4pairs_geno_%s.tsv", target))
write.table(B, f, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\n  Saved: %s\n", f))
