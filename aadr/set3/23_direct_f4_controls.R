# ==============================================================================
# set3/23_direct_f4_controls.R -- is a target different from present-day controls?
#
# f4(Mbuti, T; A, B) compared between targets is NOT a test of T: every target
# shares the noise (and any data-quality difference) of the reference groups A
# and B. In one run on medieval Polish site groups a z of -3.8 for the target
# came with a median of -2.8 over 35 present-day controls and -2.4 for Han.
# The statistic that answers the question is
#
#     f4(C, T; A, B) = f4(Mbuti, T; A, B) - f4(Mbuti, C; A, B)
#
# with C = present-day control individuals pooled under one label, computed
# from genotypes on the SNPs of each quadruple, with its own block jackknife.
# Negative = T leans toward A more than the controls do.
#
# Three outputs:
#   pooled  f4(C, target; A, B) for every requested pair
#   sub     the same with each control sub-group (the part of the control label
#           between the prefix and the trailing _NN) as C on its own
#   loo     every control as the target against the pooled other controls:
#           the calibration (SD of z should be near 1) and the distribution the
#           target has to fall outside of
#
# Before reading a null as "no difference", run a positive control (hold real
# members out of A, or draw a synthetic genome from half of A): in the run that
# motivated this script an ideal member reached a median |z| of 0.7, i.e. the
# statistic had no power to place anyone.
#
# Usage:  Rscript aadr/set3/23_direct_f4_controls.R <plink_prefix> <target> <control_regex> <pairs.tsv> <out_prefix>
#   plink_prefix   fileset with FID = population label; each control individual
#                  its own label, e.g. M_Czech_01 (see set6/41_modern_controls.R)
#   control_regex  e.g. '^M_'
#   pairs.tsv      two tab-separated columns A, B (no header); a label may be
#                  several populations joined by '+', which are pooled
# Env:    DROP  comma-separated labels to exclude (e.g. a duplicate of a control)
#         JOBS  parallel leave-one-out runs (default 4)
# Output: <out_prefix>_{pooled,sub,loo}.tsv and a summary on stdout
# ==============================================================================
suppressPackageStartupMessages({library(admixtools); library(parallel)})
options(width = 200)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("Usage: Rscript 23_direct_f4_controls.R <plink_prefix> <target> <control_regex> <pairs.tsv> <out_prefix>")
pref <- normalizePath(paste0(args[1], ".bed")); pref <- sub("\\.bed$", "", pref)
target <- args[2]; cre <- args[3]; out <- args[5]
drop <- strsplit(Sys.getenv("DROP", ""), ",")[[1]]
jobs <- as.integer(Sys.getenv("JOBS", "4"))
# colClasses: a label such as "T" or "F" must not turn into a logical
fam <- read.table(paste0(pref, ".fam"), stringsAsFactors = FALSE, colClasses = "character")
pairs <- read.table(args[4], sep = "\t", stringsAsFactors = FALSE, colClasses = "character", col.names = c("A", "B"))
ctl <- setdiff(grep(cre, unique(fam[[1]]), value = TRUE), c(drop, target))
if (length(ctl) < 5) stop("fewer than 5 control labels match ", cre)
if (!target %in% fam[[1]]) stop("target not in fileset: ", target)
grp <- lapply(unique(c(pairs$A, pairs$B)), function(x) strsplit(x, "+", fixed = TRUE)[[1]])
names(grp) <- unique(c(pairs$A, pairs$B))
miss <- setdiff(unlist(grp), fam[[1]])
if (length(miss)) stop("labels missing from fileset: ", paste(miss, collapse = ", "))
if (anyDuplicated(unlist(grp))) stop("a population appears in more than one pooled label")
pool_lab <- setNames(rep(names(grp), lengths(grp)), unlist(grp))
subgroup <- sub("_[0-9A-Za-z]+$", "", ctl)          # M_Czech_01 -> M_Czech

tmp <- tempfile("direct_f4_"); dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
run <- function(tag, relabel, pop1, pop2) {
  # relabel: function(old FID vector) -> new FID vector; bed/bim are linked, only .fam differs
  p <- file.path(tmp, tag)
  f <- fam; f[[1]] <- relabel(fam[[1]])
  write.table(f, paste0(p, ".fam"), quote = FALSE, row.names = FALSE, col.names = FALSE)
  for (e in c(".bed", ".bim")) file.symlink(paste0(pref, e), paste0(p, e))
  pc <- do.call(rbind, lapply(pop1, function(c1) data.frame(pop1 = c1, pop2 = pop2, pop3 = pairs$A, pop4 = pairs$B)))
  r <- as.data.frame(suppressWarnings(f4(p, pc, allsnps = TRUE, verbose = FALSE)))
  if (nrow(r) != nrow(pc)) stop(tag, ": f4 returned ", nrow(r), " rows, expected ", nrow(pc))
  r
}
base <- function(x) { y <- x; k <- x %in% names(pool_lab); y[k] <- pool_lab[x[k]]; y[x %in% drop] <- "f4DROP"; y }

pooled <- run("pooled", function(x) { y <- base(x); y[x %in% ctl] <- "f4CTL"; y }, "f4CTL", target)
subs <- unique(subgroup[table(subgroup)[subgroup] >= 5])
sub <- if (length(subs) >= 2) run("sub", function(x) { y <- base(x); k <- match(x, ctl); y[!is.na(k)] <- paste0("f4SUB_", subgroup[k[!is.na(k)]]); y },
                                    paste0("f4SUB_", subs), target) else NULL
loo <- do.call(rbind, mclapply(ctl, function(cc) {
  r <- run(paste0("loo_", cc), function(x) { y <- base(x); y[x %in% ctl] <- "f4CTL"; y[x == cc] <- "f4TGT"; y[x == target] <- "f4DROP"; y }, "f4CTL", "f4TGT")
  r$control <- cc; r }, mc.cores = jobs))
if (!is.data.frame(loo) || length(unique(loo$control)) != length(ctl)) stop("leave-one-out runs failed")

w <- function(x, tag) write.table(x, sprintf("%s_%s.tsv", out, tag), sep = "\t", quote = FALSE, row.names = FALSE)
w(pooled, "pooled"); if (!is.null(sub)) w(sub, "sub"); w(loo, "loo")

cat("================================================================================\n")
cat(sprintf("  f4(C, %s; A, B): %d controls pooled, %d pair(s); negative = %s leans to A\n", target, length(ctl), nrow(pairs), target))
cat("================================================================================\n")
bar <- qnorm(1 - 0.025 / nrow(pairs))
res <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
  k <- pooled$pop3 == pairs$A[i] & pooled$pop4 == pairs$B[i]; z <- pooled$z[k]
  lz <- loo$z[loo$pop3 == pairs$A[i] & loo$pop4 == pairs$B[i]]
  sz <- if (is.null(sub)) "" else paste(sprintf("%s %+.2f", sub("f4SUB_", "", sub$pop1[sub$pop3 == pairs$A[i] & sub$pop4 == pairs$B[i]]),
                                              sub$z[sub$pop3 == pairs$A[i] & sub$pop4 == pairs$B[i]]), collapse = " | ")
  data.frame(A = pairs$A[i], B = pairs$B[i], z = round(z, 2), se = signif(pooled$se[k], 3), snps = pooled$n[k],
             sub_controls = sz, loo_more_extreme = sprintf("%d/%d", sum(abs(lz) >= abs(z)), length(lz)))
}))
print(res[order(-abs(res$z)), ], row.names = FALSE)
cat(sprintf("\n  pairs at |z| >= 2: %d of %d; Bonferroni bar for %d pair(s): |z| >= %.2f -> %d reach it\n",
            sum(abs(res$z) >= 2), nrow(res), nrow(res), bar, sum(abs(res$z) >= bar)))
cat(sprintf("  leave-one-out calibration: SD of z %.2f (want ~1), |z| >= 2 in %.1f %% (nominal 4.6 %%), |z| >= 3 in %.2f %%\n",
            sd(loo$z), 100 * mean(abs(loo$z) >= 2), 100 * mean(abs(loo$z) >= 3)))
if (sd(loo$z) > 1.3) cat("  WARNING: poorly calibrated -- the control sub-groups differ on this axis; read the sub-control columns.\n")
cat("  Controls from neighbouring populations are not the target's own population: a shift against them\n",
    " cannot be told apart from ordinary geographic structure.\n", sep = "")
cat(sprintf("\n  Saved: %s_{pooled,%sloo}.tsv\n", out, if (is.null(sub)) "" else "sub,"))
