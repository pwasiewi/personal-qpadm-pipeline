# ==============================================================================
# 41_modern_controls.R -- is the target's Slavic-period rejection technical?
#
# The set-6 run rejects Poland_SP (Gretzinger 2025, mostly Grodek) as a single
# source for a WGS target, while Gretzinger's own qpAdm fits present-day Poles,
# Ukrainians and Belarusians as ~95-100 % Grodek. This script runs the same
# tests on present-day individuals taken from the AADR panel, each as its own
# one-person group (a single diploid genome, like the target), in ONE joint f2
# cache, so every target sees identical SNPs and outgroups:
#   - qpAdm Poland_SP alone and Trzciniec + Poland_SP (right = the set-5/30
#     distal outgroups + every unused candidate, rotating, as in 30_)
#   - f4(Mbuti, Poland_MP; Poland_SP, T)  < 0 = T outside the MP->SP lineage
#   - f4(Mbuti, T; Poland_MP, Poland_SP)  ~ 0 = T equidistant from both phases
# If the controls reject too, the target's rejection is technical (diploid vs
# pseudo-haploid capture references); if they fit and the target does not, the
# signal belongs to the target.
#
# Input: a fileset built by 40_add_external.R with the controls merged in
#   (FID = one label per control individual, e.g. M_Polish_DG), e.g.
#   env FROM_SET=set6 TO_SET=set6m GROUPS=M_Polish_DG,... Rscript aadr/set6/40_add_external.R ...
#   (pass GROUPS via `env`: GROUPS is a read-only bash variable)
# Usage: Rscript aadr/set6/41_modern_controls.R <run_dir> <target> <control_prefix>
#   e.g. SET=set6m Rscript aadr/set6/41_modern_controls.R ./PW_WGS_HO PW M_
# Output: <run_dir>/<SET>/41_controls_<target>.tsv
# ==============================================================================
suppressPackageStartupMessages(library(admixtools))
options(width = 200)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: Rscript 41_modern_controls.R <run_dir> <target> <control_prefix>")
run_dir <- args[1]; target <- args[2]; cprefix <- args[3]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "..", "set5", "pops.R"))
set_name <- Sys.getenv("SET", "set6m")
out <- file.path(run_dir, set_name)
base <- file.path(out, paste0("set2_", target, "_all"))
if (!file.exists(paste0(base, ".bed"))) stop("no fileset at ", base)

# Same pooling and candidate lists as set5/30_trzciniec_tests.R (keep in sync).
POOL <- c("Ukraine_EIA1_ForestSteppe_Scythian" = "Ukraine_EIA_ForestSteppe",
          "Ukraine_EIA1_ForestSteppe_Scythian-1" = "Ukraine_EIA_ForestSteppe",
          "Ukraine_EIA2_ForestSteppe_Scythian" = "Ukraine_EIA_ForestSteppe",
          "Ukraine_EIA2_BuhDniester_ForestSteppe_Scythian" = "Ukraine_EIA_ForestSteppe",
          "Ukraine_Kyiv_EIA1_ForestSteppe_Scythian-1" = "Ukraine_EIA_ForestSteppe",
          "Ukraine_Classical" = "Ukraine_Chernyakhiv_era",
          "Ukraine_Shushaku_Classical_Chernyakhov" = "Ukraine_Chernyakhiv_era")
SOUTHEAST <- c("Ukraine_EIA_ForestSteppe", "Ukraine_MIA_Scythian", "Ukraine_Chernyakhiv_era",
               "Moldova_Scythian", "Ukraine_LIA_Scythian")
MIGRATION <- c("Poland_MP", "Poland_SP", "NWUkraine_SP",
               "EGermany_MP", "EGermany_SP", "NWBalkan_SP", "NWBalkan_MP", "Latvia_MA")
F4_ONLY <- c("Ukraine_LBA_Vysotska", "Ukraine_LIA", "Ukraine_Roman_BuhDniester")
TRZ <- "Poland_BA_Trzciniec"

pre <- file.path(out, paste0("set6c_", target, "_pooled"))
for (ext in c(".bed", ".bim")) {
  if (file.exists(paste0(pre, ext))) file.remove(paste0(pre, ext))
  file.symlink(normalizePath(paste0(base, ext)), paste0(pre, ext))
}
fam <- read.table(paste0(base, ".fam"), stringsAsFactors = FALSE, colClasses = "character")
hit <- fam[[1]] %in% names(POOL); fam[[1]][hit] <- POOL[fam[[1]][hit]]
write.table(fam, paste0(pre, ".fam"), quote = FALSE, row.names = FALSE, col.names = FALSE)
counts <- table(fam[[1]])
present <- function(p) p[p %in% names(counts)]

controls <- sort(grep(paste0("^", cprefix), names(counts), value = TRUE))
if (!length(controls)) stop("no control groups with prefix ", cprefix)
targets <- c(target, controls)
pool_cand <- present(unique(c(setdiff(CANDIDATES, c(names(POOL), F4_ONLY)), SOUTHEAST, MIGRATION)))
pool_cand <- pool_cand[as.integer(counts[pool_cand]) >= 2]
right_fixed <- present(RIGHT_DISTAL)
if (!all(c("Poland_SP", "Poland_MP", TRZ) %in% pool_cand)) stop("Poland_SP / Poland_MP / Trzciniec missing")

f2dir <- file.path(out, paste0("f2cache41_", target))
extract_f2(pre, outdir = f2dir, pops = c(targets, right_fixed, pool_cand), maxmiss = 0,
           maxmem = 1000, overwrite = TRUE, format = "plink", verbose = FALSE)
f2b <- read_f2(f2dir)
nsnp <- sum(readRDS(file.path(f2dir, "block_lengths_f2.rds")))
cat(sprintf("joint cache: %d targets (%s + %d controls), %d candidates, %s SNPs\n",
            length(targets), target, length(controls), length(pool_cand), format(nsnp, big.mark = ",")))

qp <- function(t, left) {
  right <- c(right_fixed, setdiff(pool_cand, left))
  m <- tryCatch(suppressMessages(qpadm(f2b, left = left, right = right, target = t, verbose = FALSE)),
                error = function(e) NULL)
  if (is.null(m)) return(c(p = NA, w = NA, se = NA))
  w <- m$weights[match(left, m$weights$left), ]
  c(p = m$rankdrop$p[m$rankdrop$f4rank == length(left) - 1L], w = w$weight[length(left)], se = w$se[length(left)])
}
fa <- f4(f2b, "Mbuti", "Poland_MP", "Poland_SP", targets)
fb <- f4(f2b, "Mbuti", targets, "Poland_MP", "Poland_SP")
res <- do.call(rbind, lapply(targets, function(t) {
  a <- qp(t, "Poland_SP"); b <- qp(t, c(TRZ, "Poland_SP"))
  # The weight SE is the point of this control: without it the per-individual
  # weights look like measurements when they are ~+-0.13 each (the two sources
  # are collinear in f4 space, so the mixture proportion is barely identified).
  data.frame(target = t, p_SP = a[["p"]], p_Trz_SP = b[["p"]], w_SP_in_Trz_SP = b[["w"]],
             se_SP_in_Trz_SP = b[["se"]],
             z_MP_SP_T = fa$z[fa$pop4 == t], z_T_MP_SP = fb$z[fb$pop2 == t], stringsAsFactors = FALSE)
}))
res$SP_alone <- ifelse(res$p_SP < 0.05, "REJECTED", "fit")
res$group <- ifelse(res$target == target, target, sub("_[0-9]+$", "", sub(paste0("^", cprefix), "", res$target)))
print(transform(res[, c("target", "p_SP", "SP_alone", "p_Trz_SP", "w_SP_in_Trz_SP", "se_SP_in_Trz_SP",
                        "z_MP_SP_T", "z_T_MP_SP")],
                p_SP = signif(p_SP, 3), p_Trz_SP = signif(p_Trz_SP, 3), w_SP_in_Trz_SP = round(w_SP_in_Trz_SP, 3),
                se_SP_in_Trz_SP = round(se_SP_in_Trz_SP, 3),
                z_MP_SP_T = round(z_MP_SP_T, 2), z_T_MP_SP = round(z_T_MP_SP, 2)), row.names = FALSE)

cat("\n=== per group: Poland_SP alone rejected (p < 0.05), median p, median z of f4(Mbuti, Poland_MP; Poland_SP, T) ===\n")
agg <- do.call(rbind, lapply(split(res, res$group), function(d)
  data.frame(group = d$group[1], n = nrow(d), rejected = sum(d$p_SP < 0.05, na.rm = TRUE),
             median_p_SP = signif(median(d$p_SP, na.rm = TRUE), 3),
             median_z_MP_SP_T = round(median(d$z_MP_SP_T), 2),
             mean_w = round(mean(d$w_SP_in_Trz_SP), 3), sd_w = round(sd(d$w_SP_in_Trz_SP), 3),
             mean_se = round(mean(d$se_SP_in_Trz_SP), 3))))
print(agg, row.names = FALSE)
# Identification diagnostic: if the pooled within-group SD of the weight is no
# larger than its mean SE, the per-individual weights carry no detectable signal
# and group means must not be read as a cline.
ctl <- res[res$target != target, ]
if (nrow(ctl) > 2) cat(sprintf(
  "  weight identification: pooled within-group SD %.3f vs mean SE %.3f; between-group SD of means %.3f\n",
  sqrt(mean(tapply(ctl$w_SP_in_Trz_SP, ctl$group, var), na.rm = TRUE)),
  mean(ctl$se_SP_in_Trz_SP), sd(tapply(ctl$w_SP_in_Trz_SP, ctl$group, mean), na.rm = TRUE)))
write.table(res, file.path(out, paste0("41_controls_", target, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\n  Saved: %s/41_controls_%s.tsv\n", out, target))
