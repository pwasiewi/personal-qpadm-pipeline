# ==============================================================================
# 42_source_competition.R -- can the competing source hypotheses be told apart?
#
# 41_modern_controls.R showed that in Trzciniec + Poland_SP the mixture weight
# carries SE ~0.13 per individual, so the weight cannot be read as an ancestry
# proportion. That leaves the prior question unanswered: are the candidate
# sources even distinguishable from one another by this outgroup set, and does
# any one of them survive when a rival is moved into the right side?
#
# Three tests, all on the joint f2 cache built by 41_modern_controls.R:
#   A. qpWave pairwise clade test between candidate sources (target-free).
#      p(rank 0) > 0.05 = the pair is a clade w.r.t. the outgroups, i.e. the two
#      are NOT distinguishable and no weight between them is identified.
#   B. Model competition (Reich-lab procedure) for single sources: fit source A
#      with rival B moved into the right set. A model that survives its rivals
#      is a better proxy than one that only survives the base outgroups.
#   C. The same competition for the two-source hypotheses the project cares
#      about -- local Bronze Age + {Slavic-period Poland | NW Ukraine | Baltic
#      LBA} -- each run with the rival second sources in the right set.
#
# Usage: SET=set6m Rscript aadr/set6/42_source_competition.R <run_dir> <target>
#   e.g. SET=set6m Rscript aadr/set6/42_source_competition.R ./PW_WGS_HO PW
# Env: CONTROLS=1 also runs B and C for every M_* control individual (slow).
# Output: <run_dir>/<SET>/42_{qpwave,compete1,compete2}_<target>.tsv
# ==============================================================================
suppressPackageStartupMessages(library(admixtools))
options(width = 200)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript 42_source_competition.R <run_dir> <target>")
run_dir <- args[1]; target <- args[2]
set_name <- Sys.getenv("SET", "set6m")
do_controls <- nzchar(Sys.getenv("CONTROLS", ""))
out <- file.path(run_dir, set_name)
f2dir <- file.path(out, paste0("f2cache41_", target))
if (!dir.exists(f2dir)) stop("no f2 cache at ", f2dir, " -- run 41_modern_controls.R first")
f2b <- read_f2(f2dir)
pops <- dimnames(f2b)[[1]]

RIGHT <- c("Mbuti", "Russia_UstIshim_IUP", "Russia_Kostenki_UP", "Han", "Papuan", "Karitiana",
           "Israel_Natufian", "Iran_GanjDareh_N", "Georgia_KotiasKlde_Mesolithic", "Morocco_Iberomaurusian")
RIGHT <- intersect(RIGHT, pops)
TRZ <- "Poland_BA_Trzciniec"
# The sources the two live hypotheses rest on: a local Bronze Age substrate, the
# Slavic-period groups (Gródek and Volhynia), the Migration-Period layer, and the
# Baltic LBA groups that stand in for a northern/Trzciniec-derived population.
KEY <- intersect(c(TRZ, "Poland_SP", "Poland_MP", "NWUkraine_SP", "EGermany_SP",
                   "Latvia_LBA_FlatGraves", "Lithuania_LBA", "Estonia_LBA_StoneCistGraves",
                   "Ukraine_Chernyakhiv_era", "Moldova_Scythian"), pops)
targets <- c(target, if (do_controls) sort(grep("^M_", pops, value = TRUE)))
cand_all <- setdiff(pops, c(RIGHT, grep("^M_", pops, value = TRUE), target))

# ---- A. qpWave: is each pair of candidate sources a clade w.r.t. the outgroups? ----
cat("=== A. qpWave pairwise clade test (p > 0.05 = NOT distinguishable by these outgroups) ===\n")
prs <- t(combn(KEY, 2))
resA <- do.call(rbind, lapply(seq_len(nrow(prs)), function(i) {
  w <- tryCatch(suppressMessages(qpwave(f2b, left = prs[i, ], right = RIGHT, verbose = FALSE)),
                error = function(e) NULL)
  if (is.null(w)) return(NULL)
  r <- w$rankdrop[w$rankdrop$f4rank == 0, ]
  data.frame(pop1 = prs[i, 1], pop2 = prs[i, 2], chisq = r$chisq, p_clade = r$p, stringsAsFactors = FALSE)
}))
resA$distinguishable <- ifelse(resA$p_clade < 0.05, "yes", "NO -- weight unidentified")
resA <- resA[order(resA$p_clade), ]
print(transform(resA, chisq = round(chisq, 1), p_clade = signif(p_clade, 3)), row.names = FALSE)
write.table(resA, file.path(out, paste0("42_qpwave_", target, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

# NOTE: the base model must use the FIXED deep outgroups only. Script 30/41 use a
# rotating right set that already contains every rival, which makes competition a
# no-op (p_base == p_competed exactly) -- that is why their models mostly reject.
fit <- function(t, left, extra_right) {
  right <- setdiff(unique(c(RIGHT, extra_right)), left)
  m <- tryCatch(suppressMessages(qpadm(f2b, left = left, right = right, target = t, verbose = FALSE)),
                error = function(e) NULL)
  if (is.null(m)) return(data.frame(p = NA_real_, w_last = NA_real_, se_last = NA_real_, min_w = NA_real_))
  w <- m$weights[match(left, m$weights$left), ]
  data.frame(p = m$rankdrop$p[m$rankdrop$f4rank == length(left) - 1L],
             w_last = w$weight[length(left)], se_last = w$se[length(left)], min_w = min(w$weight))
}

# ---- B. single-source model competition --------------------------------------
cat("\n=== B. single source, each rival moved into the right set ===\n")
# Long format on purpose: each source has a different rival list, so a wide
# table would have row-dependent columns and cannot be rbind-ed.
singles <- setdiff(KEY, TRZ)
resB <- do.call(rbind, lapply(targets, function(t) do.call(rbind, lapply(singles, function(s) {
  base <- fit(t, s, character(0))
  do.call(rbind, lapply(setdiff(singles, s), function(riv) {
    cmp <- fit(t, s, riv)
    data.frame(target = t, source = s, rival_in_right = riv, p_base = base$p,
               p_competed = cmp$p, stringsAsFactors = FALSE)
  }))
}))))
b <- resB[resB$target == target, ]
cat("  p_base = rival absent from the right set; p_competed = rival moved into it\n")
print(transform(b[order(-b$p_competed), -1], p_base = signif(p_base, 2),
                p_competed = signif(p_competed, 2)), row.names = FALSE)
cat(sprintf("  sources surviving EVERY rival (p_competed >= 0.05): %s\n",
            paste(names(which(tapply(b$p_competed, b$source,
                                     function(x) all(x >= 0.05, na.rm = TRUE)))), collapse = ", ")))
write.table(resB, file.path(out, paste0("42_compete1_", target, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- C. two-source hypotheses, rivals in the right set -----------------------
cat("\n=== C. local Bronze Age + X, with the rival second sources in the right set ===\n")
X <- intersect(c("Poland_SP", "NWUkraine_SP", "EGermany_SP", "Latvia_LBA_FlatGraves", "Lithuania_LBA"), pops)
resC <- do.call(rbind, lapply(targets, function(t) do.call(rbind, lapply(X, function(x) {
  base <- fit(t, c(TRZ, x), character(0))
  comp <- fit(t, c(TRZ, x), setdiff(X, x))
  data.frame(target = t, model = paste0("Trz + ", x), p_base = base$p, w_X = base$w_last, se_X = base$se_last,
             p_rivals_in_right = comp$p, w_X_comp = comp$w_last, se_X_comp = comp$se_last,
             stringsAsFactors = FALSE)
}))))
print(transform(resC[resC$target == target, -1], p_base = signif(p_base, 3), w_X = round(w_X, 3),
                se_X = round(se_X, 3), p_rivals_in_right = signif(p_rivals_in_right, 3),
                w_X_comp = round(w_X_comp, 3), se_X_comp = round(se_X_comp, 3)), row.names = FALSE)
write.table(resC, file.path(out, paste0("42_compete2_", target, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

if (do_controls) {
  cat("\n=== C, controls: how many of each group keep a surviving model ===\n")
  cc <- resC[resC$target != target, ]
  cc$group <- sub("_[0-9]+$", "", sub("^M_", "", cc$target))
  agg <- do.call(rbind, lapply(split(cc, list(cc$group, cc$model), drop = TRUE), function(d)
    data.frame(group = d$group[1], model = d$model[1], n = nrow(d),
               fit_base = sum(d$p_base >= 0.05, na.rm = TRUE),
               fit_competed = sum(d$p_rivals_in_right >= 0.05, na.rm = TRUE),
               mean_w = round(mean(d$w_X, na.rm = TRUE), 3))))
  print(agg[order(agg$model, agg$group), ], row.names = FALSE)
}
cat(sprintf("\n  Saved: %s/42_*_%s.tsv\n", out, target))
