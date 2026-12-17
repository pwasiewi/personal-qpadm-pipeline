# PW — state of the analysis after an outside review (2026-12-17)

The October results in `PW_WGS_aadr.md` and `PW_WGS_aadr_gretzinger.md` were given to two
independent outside reviewers in five rounds. Each objection was checked against the scripts and
tables, and the missing controls were run with the reading rule fixed before the output. **Where
this page and the two older reports disagree, this page is the current statement.** Short labels
only; no personal data is in this repository.

What the review added to the method, in one line each:

| Control that was missing | What it showed | Script |
|---|---|---|
| Present-day individuals through the same single-source models as the target | the "fits" are shared by 27-28 of 34 neighbours | `set6/41_modern_controls.R` (design), any set-2 cache with one-person control groups |
| Other targets (present-day and non-European) in f4(Mbuti, T; A, B) | a z of -3.8 for the target came with -2.8 for controls and -2.4 for Han | `set3/22_region_f4_geno.R` |
| The direct statistic f4(C, T; A, B) with sub-controls and leave-one-out | 0 of 36 region pairs at abs(z) >= 2 | `set3/23_direct_f4_controls.R` |
| A positive control: real members held out, synthetic members drawn from half a group | an ideal member cannot be placed (median abs(z) 0.71) | described in `set3/README.md` |
| Odd / even chromosomes and random genome halves | verdicts near p = 0.05 flip in 14 of 20 random splits | per-chromosome f2 caches combined along the block axis |
| The same person as genome and as array | identical verdicts in 17 of 17 models | - |
| Nested tests read from the jackknife SE of the weight | a chi-square difference is 1.6-5 times more confident | `qpadm()` weights, not `popdrop` rows |
| Count-matched random SNPs for a mutation-age filter | the filter adds nothing per SNP on a capture panel | - |

**In one sentence.** By f-statistics PW is an ordinary present-day Slavic-speaking Central / East
European, not distinguishable from the medieval population of Poland at the resolution of these
data; nothing separates PW from 34 present-day neighbours or places PW inside medieval Poland.

**Shown (holds under the controls that were applied)**

- The three medieval Polish sources (Piast-era `Poland_IA`, `Poland_EarlySlav`,
  `Poland_EarlyMedieval_Slav`) fit PW as single sources on both panels and in all four chromosome
  halves. The same sources fit 27-28 of 34 Belarusian, Czech and Ukrainian controls, so this
  describes present-day Slavic-speaking populations in general, not PW.
- Corded Ware, Avar-period and Conqueror sources are rejected for PW and for all 34 controls.
- Genotype platform does not matter: genome and array copies of the same person give the same
  verdict in 17 of 17 single-source models, for PW and for a Czech control.
- The direct statistic f4(controls, target; A, B) with leave-one-out is well calibrated when the
  controls are compared on region pairs (SD of z 1.04), and it detects a family (the Bodzia
  burials, z about -16).
- From the earlier reports, not rechecked in these rounds: no East-Asian, steppe-nomad or Ashkenazi
  layer (set 1); at group level, Slavic-period groups are closer to present-day Slavs than
  Migration-period groups, and the Migration-period population of south-eastern Poland is rejected
  as a single source (`PW_WGS_aadr_gretzinger.md`).

**Not shown (tested against a bar fixed beforehand and failed it)**

- A regional lean of PW within medieval Poland: 0 of 36 region pairs at abs(z) >= 2; the primary
  pair (Gniezno vs Masovia) -1.92 against a bar of 2.58.
- PW differing from the neighbours with respect to Wielbark or Scandinavian Iron Age sources:
  direct statistic z +0.99 and -0.07.
- A Baltic-ward lean of PW on alleles: f4(controls, PW; Lithuania_LBA, Wielbark) z -1.88, with the
  one Polish control at -1.57 and no Belarusian or Ukrainian control beyond PW. This reads "the two
  Poles sit at one end of a pool of neighbours" and cannot be told apart from "PW" without Polish
  controls. Global25 shows the same lean; it is "probable from G25 only".
- Any two-source model: Lusatian + Avar is a candidate only (Avar weight z 3.95 on 1240K, 2.30 on
  HO; Lusatian is three individuals and not stable); the East-Baltic + Iron Age pairs of set 4 came
  from about 230 models with p in the 0.05-0.15 band.
- A hunter-gatherer (WHG) share in the distal model: 0.05 +- 0.06; the model without it fits on
  1240K (p 0.66) and is marginal on HO (p 0.040).
- Lithuania_LBA as a source: fits on the full data, is rejected on one 1240K half (p 0.013), fits
  15 of 34 controls.
- Ukraine_IA_Lusatian as "rejected": p 0.034-0.039 on HO; it fits once any one of eight
  chromosomes is left out. Report it as near the threshold and not stable.
- A gain from a mutation-age filter on 1240K panel SNPs: none against count-matched random SNPs.
  This says nothing about Twigstats as a method.

**No power (these data cannot answer the question)**

- Placing any individual in a medieval Polish region: a synthetic ideal member reaches a median
  abs(z) of 0.71 (1.15 at PW's precision) against a bar of 3.2. The "regions" are one or two
  cemeteries each (Masovia is Plonsk 17 of 18) and are not distinguishable from one another
  (qpWave: 0 of 28 pairs distinct on HO).
- Ranking Slavic-period, Baltic Bronze Age and regional medieval sources: the sources themselves
  are not distinguishable and mixture weights between them are not identified.
- Any single-genome qpAdm verdict with p between about 0.01 and 0.2: it follows the right set, the
  SNP mask and the half of the genome used (for two such models the verdict differs between random
  genome halves in 14 of 20 splits). Fitting sources per control: 1 to 13 of 17.
- Percentages for one person from G25 / nMonte or from the own PCA.
- PCA distances beyond the first few axes, and a projected target against in-sample present-day
  populations: projected samples are shrunk; the basis has no Polish population.
- "PW against other Poles": AADR v66 holds one present-day Polish genome.
- JW: about 57,000 shared SNPs.

**Withdrawn — do not quote**

Every AADR result before 2026-10-21 (TGENO); set-1 p-values as a ranking; "Ukraine_IA_Lusatian is
the best single source"; "regions that fit / are rejected" as a regional placement; "Gniezno over
Silesia"; "Masovia vs Gniezno is the one pair where PW departs"; "disappears on transversions";
"this closes the regional question"; "both parts rejected alone: ADMIXTURE"; "Lusatian alone is
rejected at 2.5e-6"; "holds on two panels and in the Twigstats control" (nested SNP sets on the
same individuals are one confirmation); the data-type caveat; "f4 standard errors 2-3x larger" as
evidence of lost power; "5 % WHG"; nMonte percentages such as "Plonsk 69 %".

**Why the qpAdm table and the direct statistic disagree**

For a target T and a single source S, qpAdm tests the vector f4(T, S; R1, Rj) over the right
populations. The difference between two targets' vectors is f4(T1, S; R1, Rj) - f4(T2, S; R1, Rj)
= f4(T1, T2; R1, Rj), which does not contain S. So "T1 rejects source X more strongly than T2"
cannot be a statement about X: it says T1 differs from T2 relative to the right set, in a direction
that happens to add to X's misfit. Never compare qpAdm p-values between targets to learn something
about a source.

**Open (needs new data or separate work)**

A present-day Polish reference with region of origin; leave-one-out projection and separate
family / individual IDs in the PCA export; a capture / shotgun compatibility panel and the cause of
the Silesia effect (every target, including Han, is pulled away from that group); haplotype-based
comparison (IBD), in progress and not reported here; a fair Twigstats test on shotgun data; a
within-country qpWave of the target against each control population.

## Numbers behind the statements

Single-source rotating qpAdm (set 2), PW, p-values on HO / 1240K, with stability:

| Source | HO | 1240K | Chromosome halves | Present-day controls that fit (of 34) |
|---|---|---|---|---|
| Poland_EarlySlav | 0.624 | 0.115 | fits in all four | 28 |
| Poland_IA (Piast-era) | 0.395 | 0.557 | fits in all four | 27 |
| Poland_EarlyMedieval_Slav | 0.148 | 0.429 | fits in all four | 28 |
| Lithuania_LBA | 0.523 | 0.117 | rejected on 1240K even chromosomes (0.013) | 15 |
| Ukraine_IA_Lusatian | 0.0389 | 0.00712 | fits on even chromosomes (0.90 / 0.38) | 19 |
| Czechia_EarlyMedieval_EarlySlav | 0.0375 | 0.0393 | fits on even chromosomes | 31 |
| Poland_BA_Trzciniec | 0.018 | 0.000496 | not stable | 8 |
| Poland_Roman_Wielbark | 9.6e-5 | 1.3e-6 | rejected in both 1240K halves | 22 |
| Poland_IA_Wielbark | 1.5e-5 | 1.4e-7 | rejected in both 1240K halves; 0.22 on HO even | 20 |
| Sweden_IA | 8.5e-5 | 8.0e-5 | rejected in both 1240K halves; 0.22 on HO even | 18 |
| Corded Ware, Avar-period, Conqueror | <= 2e-16 | <= 2e-24 | rejected everywhere | 0 |

SNPs surviving "covered in every population": HO 46,927 (43,964 polymorphic), 1240K 82,170
(77,771). The HO SNPs are a subset of the 1240K SNPs on the same individuals. (`PW_WGS_aadr.md`
quotes a slightly earlier run: 82,172 SNPs, 40 populations, third digits of the p-values differ,
verdicts do not.)

Two-source rotating fits by weight range (new column `weight_range` of `13_rotating.R`):
1240K 40 fits = 7 inside, 18 borderline, 15 outside 0-1; HO 31 fits = 6 / 13 / 12.

Direct statistics f4(C, PW; A, B), HO, C = 34 controls (10 Belarusian, 10 Czech, 13 Ukrainian,
1 Polish; a second copy of one Czech individual removed):

| A, B | z | vs Belarusian / Czech / Ukrainian | Leave-one-out controls with larger abs(z) |
|---|---|---|---|
| Gniezno group, Masovia group | -1.92 | -1.55 / -1.85 / -2.10 | 1 of 34 |
| Gniezno group, Silesia group | -1.51 | -1.15 / -1.58 / -1.51 | 6 of 34 |
| Wielbark pooled, medieval Poles pooled | +0.99 | +0.03 / +2.41 / +0.54 | 21 of 34 |
| Sweden_IA, medieval Poles pooled | -0.07 | -0.32 / +0.76 / -0.58 | 34 of 34 |
| Lithuania_LBA, Wielbark pooled | -1.88 | -1.04 / -2.76 / -1.81 | 5 of 34 |

The same Gniezno-Silesia pair in the form f4(Mbuti, T; A, B): PW -3.84, 35 present-day controls
median -2.84, Han -2.37, Karitiana -2.25.

Positive controls for the region statistic: 18 synthetic diploid genomes drawn from half a region,
144 statistics, median abs(z) 0.71, z <= -2 in 2.1 %; 32 real held-out individuals with
>= 100,000 SNPs, median abs(z) 0.89, the only strong placements being one family.
