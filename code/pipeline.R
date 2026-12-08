# =====================================================================
#  Single-cell eQTL Mendelian randomization and colocalization
#  for spondyloarthritis and inflammatory bowel disease
#
#  Author  : Shengdi Miao
#  Contact : miaoshengdi@hunnu.edu.cn
#  Version : 1.0 (2026-12)
#
#  Analysis chain
#    Step 1  Instrument construction from OneK1K cell-type cis-eQTL
#    Step 2  Two-sample MR against seven FinnGen R12 endpoints
#    Step 3  Association filtering and multiple-testing correction
#    Step 4  Steiger directionality test
#    Step 5  Bayesian colocalization (coloc.abf)
#    Step 6  Colocalization parameter sensitivity (window, p12)
#    Step 7  Cell-type enrichment test
#    Step 8  Supplementary tables
#    Step 9  Figures
#
#  Environment: R 4.4.2; TwoSampleMR 0.6.29; coloc 5.2.3;
#               data.table 1.18.2.1; ieugwasr; forestploter; circlize;
#               locuscomparer. PLINK 1.90 binary required for clumping.
#
#  All input files are public summary statistics; no individual-level
#  data are used. See README for download instructions.
# =====================================================================


# ---------------------------------------------------------------------
# Step 0. Configuration
# ---------------------------------------------------------------------

## Project root. Override with the environment variable SPAIBD_PROJ.
PROJ <- Sys.getenv("SPAIBD_PROJ", unset = normalizePath("."))

DIR_EQTL  <- file.path(PROJ, "data", "eqtl")       # OneK1K <cell>_eqtl_table.tsv.gz
DIR_GWAS  <- file.path(PROJ, "data", "gwas")       # FinnGen R12 <phenotype>.gz
DIR_REF   <- file.path(PROJ, "data", "reference")  # gene positions, manifest, PLINK bfile
DIR_MR    <- file.path(PROJ, "output", "mr")
DIR_COLOC <- file.path(PROJ, "output", "coloc")
DIR_TAB   <- file.path(PROJ, "output", "tables")

for (d in c(DIR_MR, DIR_COLOC, DIR_TAB)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

CELLS <- c("bin", "bmem", "cd4et", "cd4nc", "cd4sox4", "cd8et", "cd8nc",
           "cd8s100b", "dc", "monoc", "mononc", "nkr", "nk", "plasma")

## FinnGen R12 endpoint files and case/control counts used for the
## case fraction s in coloc and for Steiger r2.
PHENO <- data.frame(
  pheno    = c("SpA", "AS", "AS_strict", "PsO", "CD", "UC", "IBD"),
  file     = c("finngen_R12_SPONDYLOARTHRITIS.gz",
               "finngen_R12_M13_ANKYLOSPON.gz",
               "finngen_R12_M13_ANKYLOSPON_STRICT.gz",
               "finngen_R12_L12_PSORIASIS.gz",
               "finngen_R12_K11_CD_STRICT2.gz",
               "finngen_R12_K11_UC_STRICT2.gz",
               "finngen_R12_K11_IBD_STRICT.gz"),
  phenocode= c("SPONDYLOARTHRITIS", "M13_ANKYLOSPON", "M13_ANKYLOSPON_STRICT",
               "L12_PSORIASIS", "K11_CD_STRICT2", "K11_UC_STRICT2", "K11_IBD_STRICT"),
  ncase    = c(8508, 3838, 1705, 12760, 2489, 7220, 10960),
  ncontrol = c(451874, 353224, 496755, 482181, 497622, 492160, 489388),
  stringsAsFactors = FALSE
)
PHENO$ntotal <- PHENO$ncase + PHENO$ncontrol

## Instrument parameters. These are the values actually used in the
## published analysis: cis window +/-1 Mb, LD r2 < 0.01, P < 5e-6.
EQTL_P     <- 5e-6
CLUMP_KB   <- 1000
CLUMP_R2   <- 0.01

## Colocalization parameters (default coloc.abf priors).
COLOC_WIN_GENE <- 100000   # lead variant search limited to gene +/- 100 kb
COLOC_WIN_LEAD <- 200000   # coloc window centred on the lead variant
COLOC_P1 <- 1e-4; COLOC_P2 <- 1e-4; COLOC_P12 <- 1e-4

## Sample size of the exposure (OneK1K, European ancestry).
N_EXP <- 982

## MHC definition used for the sensitivity analysis (GRCh38 coordinates).
MHC_CHR <- 6; MHC_START <- 25e6; MHC_END <- 34e6

library(data.table)
library(TwoSampleMR)
library(ieugwasr)
library(coloc)


# ---------------------------------------------------------------------
# Step 1. Instrument construction
#
# For every cell type, cis-eQTLs below EQTL_P are retained, restricted to
# variants with A2 frequency in (0.01, 0.99), and clumped with PLINK using
# the 1000 Genomes European reference panel. Each gene contributes as many
# independent instruments as survive clumping.
# ---------------------------------------------------------------------

build_instruments <- function(cell) {

  f <- file.path(DIR_EQTL, sprintf("%s_eqtl_table.tsv.gz", cell))
  if (!file.exists(f)) return(NULL)

  d <- data.table::fread(f, header = TRUE, sep = "\t", check.names = FALSE)
  d <- d[P_VALUE < EQTL_P]
  d <- d[A2_FREQ_ONEK1K > 0.01 & A2_FREQ_ONEK1K < 0.99]

  out <- vector("list", 0L)
  genes <- unique(d$GENE)

  for (g in genes) {
    gd <- d[GENE == g]
    if (nrow(gd) == 0) next

    snp <- data.frame(rsid = gd$RSID, pval = gd$P_VALUE)
    res <- tryCatch(
      ieugwasr::ld_clump_local(
        dat      = snp,
        clump_kb = CLUMP_KB,
        clump_r2 = CLUMP_R2,
        clump_p  = 1,
        bfile    = file.path(DIR_REF, "data_maf0.01_rs_ref", "data_maf0.01_rs_ref"),
        plink_bin= file.path(DIR_REF, "plink_win64", "plink.exe")),
      error = function(e) NULL)
    if (is.null(res)) next
    if (nrow(res) == 0) next

    keep <- gd[RSID %in% res$rsid]
    keep <- keep[!duplicated(RSID)]

    out[[length(out) + 1L]] <- data.frame(
      SNP                    = keep$RSID,
      chr.exposure           = keep$CHR,
      pos.exposure           = keep$POS,
      effect_allele.exposure = keep$A1,
      other_allele.exposure  = keep$A2,
      eaf.exposure           = keep$A2_FREQ_ONEK1K,
      beta.exposure          = keep$beta,
      se.exposure            = keep$se,
      pval.exposure          = keep$P_VALUE,
      samplesize.exposure    = N_EXP,
      id.exposure            = paste(cell, g, sep = "__"),
      exposure               = paste(cell, " / ", g, sep = ""),
      stringsAsFactors = FALSE)
  }

  if (length(out) == 0) return(NULL)
  rbindlist(out)
}

instruments <- rbindlist(lapply(CELLS, build_instruments), fill = TRUE)
instruments <- instruments[!duplicated(paste(id.exposure, SNP))]

## Instrument strength: F = beta^2 / se^2 for a single variant.
instruments[, F := (beta.exposure^2) / (se.exposure^2)]

fwrite(instruments, file.path(DIR_TAB, "instruments.csv"))

cat(sprintf("Instruments: %d variants, %d gene-cell combinations, %d genes\n",
            nrow(instruments),
            uniqueN(instruments$id.exposure),
            uniqueN(instruments[, tstrsplit(id.exposure, "__")[[2]]])))
cat(sprintf("F statistic: min %.2f, median %.2f, max %.2f, n(F<10) = %d\n",
            min(instruments$F), median(instruments$F), max(instruments$F),
            sum(instruments$F < 10)))


# ---------------------------------------------------------------------
# Step 2. Two-sample MR
#
# For each endpoint the instruments are extracted, harmonised against the
# FinnGen summary statistics, and variants showing an association with the
# outcome (P < 0.05) are removed. This filter is part of the original
# analysis and is retained here unchanged.
# ---------------------------------------------------------------------

run_mr <- function(ph) {

  gwas_file <- file.path(DIR_GWAS, PHENO$file[PHENO$pheno == ph])
  if (!file.exists(gwas_file)) return(NULL)

  exposure_dat <- read_exposure_data(
    filename          = file.path(DIR_TAB, "instruments.csv"),
    sep               = ",",
    snp_col           = "SNP",
    beta_col          = "beta.exposure",
    se_col            = "se.exposure",
    pval_col          = "pval.exposure",
    effect_allele_col = "effect_allele.exposure",
    other_allele_col  = "other_allele.exposure",
    eaf_col           = "eaf.exposure",
    id_col            = "id.exposure",
    phenotype_col     = "exposure",
    samplesize_col    = "samplesize.exposure",
    chr_col           = "chr.exposure",
    pos_col           = "pos.exposure",
    clump             = FALSE)

  outcome_dat <- read_outcome_data(
    snps              = exposure_dat$SNP,
    filename          = gwas_file,
    sep               = "\t",
    snp_col           = "rsids",
    beta_col          = "beta",
    se_col            = "sebeta",
    effect_allele_col = "alt",
    other_allele_col  = "ref",
    pval_col          = "pval",
    eaf_col           = "af_alt")

  outcome_dat$outcome <- ph

  ## Allele harmonisation. action = 2 keeps pairs that can be inferred
  ## in either direction; palindromic variants with intermediate allele
  ## frequency are dropped by TwoSampleMR.
  dat <- harmonise_data(exposure_dat, outcome_dat, action = 2)

  ## Outcome-association filter retained from the original analysis.
  dat <- dat[dat$pval.outcome > 0.05, ]

  dir.create(file.path(DIR_MR, ph), showWarnings = FALSE, recursive = TRUE)

  fwrite(dat[dat$mr_keep == "TRUE", ], file.path(DIR_MR, ph, "harmonised.csv"))
  fwrite(harmonise_check(dat),          file.path(DIR_MR, ph, "harmonise_check.csv"))

  mr_res <- mr(dat)
  mr_res <- generate_odds_ratios(mr_res)
  fwrite(mr_res, file.path(DIR_MR, ph, "mr_results.csv"))

  het <- mr_heterogeneity(dat)
  fwrite(het, file.path(DIR_MR, ph, "heterogeneity.csv"))

  ple <- mr_pleiotropy_test(dat)
  fwrite(ple, file.path(DIR_MR, ph, "pleiotropy.csv"))

  invisible(TRUE)
}

for (ph in PHENO$pheno) {
  cat("MR:", ph, "\n")
  run_mr(ph)
}


# ---------------------------------------------------------------------
# Step 3. Association filtering and multiple-testing correction
#
# Primary estimate per gene-cell-outcome: Wald ratio when a single
# instrument is available, IVW otherwise. Three filters are applied in
# the order used in the manuscript: nominal P < 0.05, consistent OR
# direction across all methods, and MR-Egger intercept P >= 0.05.
#
# Four Benjamini-Hochberg families are reported:
#   q_family : all primary estimates within one endpoint
#   q_pooled : all primary estimates across the seven endpoints
#   q_gene   : one test per gene within each endpoint (smallest P)
#   q_panel  : tests restricted to the colocalization gene panel
# ---------------------------------------------------------------------

prim <- rbindlist(lapply(PHENO$pheno, function(ph) {
  f <- file.path(DIR_MR, ph, "mr_results.csv")
  if (!file.exists(f)) return(NULL)
  d <- fread(f)
  d1 <- d[nsnp == 1 & method == "Wald ratio"]
  d2 <- d[nsnp > 1 & method == "Inverse variance weighted"]
  p <- rbind(d1, d2)
  p <- p[!duplicated(p$exposure)]
  p[, pheno := ph]
  p[, cell := sub("__.*$", "", id.exposure)]
  p[, gene := sub("^.*__", "", id.exposure)]
  p
}), fill = TRUE)

prim[, pval := as.numeric(pval)]
prim[, or   := as.numeric(or)]

for (ph in PHENO$pheno) {
  f <- file.path(DIR_MR, ph, "mr_results.csv")
  if (!file.exists(f)) next
  d <- fread(f)
  keep_dir <- sapply(split(d, d$id.exposure), function(x)
    all(x$or > 1, na.rm = TRUE) || all(x$or < 1, na.rm = TRUE))
  dir_expo <- names(keep_dir)[keep_dir]

  pf <- file.path(DIR_MR, ph, "pleiotropy.csv")
  ple_expo <- character(0)
  if (file.exists(pf)) {
    pe <- fread(pf)
    pe <- pe[!is.na(pval) & pval < 0.05]
    ple_expo <- as.character(pe$exposure)
  }

  idx <- which(prim$pheno == ph)
  prim[idx, pass_dir  := exposure %in% dir_expo]
  prim[idx, pass_ple  := !(exposure %in% ple_expo)]
}

prim[, pass_nominal := pval < 0.05]
prim[, candidate    := pass_nominal & pass_dir & pass_ple]

prim[, q_family := NA_real_]
for (ph in PHENO$pheno) {
  idx <- which(prim$pheno == ph)
  prim$q_family[idx] <- p.adjust(prim$pval[idx], method = "BH")
}
prim[, q_pooled := p.adjust(prim$pval, method = "BH")]

gmin <- prim[, .(pval = min(pval),
                 exposure = exposure[which.min(pval)],
                 gene = gene[1]),
             by = .(pheno, gene)]
gmin[, q_gene := NA_real_]
for (ph in PHENO$pheno) {
  idx <- which(gmin$pheno == ph)
  gmin$q_gene[idx] <- p.adjust(gmin$pval[idx], method = "BH")
}
prim <- merge(prim, gmin[, .(pheno, gene, q_gene)], by = c("pheno", "gene"), all.x = TRUE)

## Colocalization gene panel: the set of genes tested in coloc, written by
## Step 5 on the first run. On the first pass the panel is empty, so
## q_panel is reported for none of the tests; re-running after Step 5 has
## produced coloc_all_regions.csv fills it in.
panel_file <- file.path(DIR_COLOC, "coloc_all_regions.csv")
if (file.exists(panel_file)) {
  panel <- unique(as.character(fread(panel_file)$gene))
} else {
  panel <- character(0)
}
prim[, in_panel := gene %in% panel]
prim[, q_panel := NA_real_]
idx <- which(prim$in_panel)
if (length(idx)) prim$q_panel[idx] <- p.adjust(prim$pval[idx], method = "BH")

fwrite(prim, file.path(DIR_TAB, "mr_all_estimates.csv"))

reported <- prim[candidate == TRUE][order(pval)]
reported <- reported[!duplicated(paste(pheno, exposure))]
fwrite(reported, file.path(DIR_TAB, "mr_reported.csv"))

cat(sprintf("\nTests: %d | nominal P<0.05: %d | reported: %d\n",
            nrow(prim), sum(prim$pass_nominal), nrow(reported)))
cat(sprintf("Minimum q: family %.3f | pooled %.3f | gene %.3f\n",
            min(prim$q_family, na.rm = TRUE),
            min(prim$q_pooled, na.rm = TRUE),
            min(prim$q_gene, na.rm = TRUE)))
cat(sprintf("Tests with q < 0.05: family %d | pooled %d | panel %d\n",
            sum(prim$q_family < 0.05, na.rm = TRUE),
            sum(prim$q_pooled < 0.05, na.rm = TRUE),
            sum(prim$q_panel < 0.05, na.rm = TRUE)))


# ---------------------------------------------------------------------
# Step 4. Steiger directionality test
#
# TwoSampleMR::directionality_test() is applied to every reported
# association. It returns the variance explained in exposure and outcome,
# the Steiger p value and the inferred causal direction.
# ---------------------------------------------------------------------

steiger_all <- rbindlist(lapply(PHENO$pheno, function(ph) {
  f <- file.path(DIR_MR, ph, "harmonised.csv")
  if (!file.exists(f)) return(NULL)
  dat <- fread(f)
  sub <- dat[dat$id.exposure %in% unique(fread(file.path(DIR_TAB, "mr_reported.csv"))[pheno == ph]$exposure)]
  if (nrow(sub) == 0) return(NULL)
  res <- tryCatch(TwoSampleMR::directionality_test(sub), error = function(e) NULL)
  if (is.null(res)) return(NULL)
  res[, pheno := ph]
  res
}), fill = TRUE)

fwrite(steiger_all, file.path(DIR_TAB, "steiger.csv"))

cat(sprintf("\nSteiger: %d associations | correct direction %d | max p %.3g\n",
            nrow(steiger_all), sum(steiger_all$correct_causal_direction),
            max(steiger_all$steiger_pval, na.rm = TRUE)))


# ---------------------------------------------------------------------
# Step 5. Bayesian colocalization
#
# coloc.abf is run on every reported association whose gene has a
# coordinate entry. The lead variant is the variant with the smallest
# eQTL P within gene +/- 100 kb; the colocalization window spans
# lead +/- 200 kb and is additionally truncated to gene +/- 100 kb,
# reproducing the original analysis.
#
# dataset1 (eQTL) is quantitative, dataset2 (FinnGen) is case-control
# with case fraction s.
# ---------------------------------------------------------------------

gene_pos <- fread(file.path(DIR_REF, "refer.genePos.txt"))
setnames(gene_pos, c("Gene", "Chr", "Start", "End"))

run_coloc <- function(ph, cell, gene) {

  pos <- gene_pos[Gene == gene]
  if (nrow(pos) == 0) return(NULL)

  eqtl_file <- file.path(DIR_EQTL, sprintf("%s_eqtl_table.tsv.gz", cell))
  if (!file.exists(eqtl_file)) return(NULL)

  q <- data.table::fread(eqtl_file, header = TRUE, sep = "\t", check.names = FALSE)
  q <- q[GENE == gene]
  q <- q[CHR == pos$Chr[1] & POS >= pos$Start[1] - COLOC_WIN_GENE &
         POS <= pos$End[1] + COLOC_WIN_GENE]
  if (nrow(q) == 0) return(NULL)

  q <- q[!duplicated(RSID)]
  q[, varbeta := se^2]
  q[, MAF := pmin(A2_FREQ_ONEK1K, 1 - A2_FREQ_ONEK1K)]
  q <- q[MAF > 0 & MAF < 1 & !is.na(MAF)]

  lead_pos <- q[order(P_VALUE)]$POS[1]
  q <- q[POS > lead_pos - COLOC_WIN_LEAD & POS < lead_pos + COLOC_WIN_LEAD]

  gwas_file <- file.path(DIR_GWAS, PHENO$file[PHENO$pheno == ph])
  g <- data.table::fread(gwas_file, header = TRUE, sep = "\t", check.names = FALSE)
  g <- g[rsids %in% q$RSID]
  g <- g[!duplicated(rsids)]
  if (nrow(g) == 0) return(NULL)

  g[, varbeta := sebeta^2]
  g[, MAF := pmin(af_alt, 1 - af_alt)]
  g <- g[MAF > 0 & MAF < 1 & !is.na(MAF)]

  same <- intersect(q$RSID, g$rsids)
  if (length(same) < 2) return(NULL)

  q <- q[RSID %in% same][order(RSID)]
  g <- g[rsids %in% same][order(rsids)]

  nc <- PHENO$ncase[PHENO$pheno == ph]
  nt <- PHENO$ntotal[PHENO$pheno == ph]

  invisible(capture.output({
    res <- coloc.abf(
      dataset1 = list(snp = q$RSID, beta = q$beta, varbeta = q$varbeta,
                      N = N_EXP, MAF = q$MAF, type = "quant"),
      dataset2 = list(snp = g$rsids, beta = g$beta, varbeta = g$varbeta,
                      N = nt, MAF = g$MAF, s = nc / nt, type = "cc"),
      p1 = COLOC_P1, p2 = COLOC_P2, p12 = COLOC_P12)
  }))

  data.table(pheno = ph, cell = cell, gene = gene,
             nSNP = length(same),
             lead_snp = q$RSID[1], lead_pos = lead_pos,
             PP.H0 = res$summary[2], PP.H1 = res$summary[3],
             PP.H2 = res$summary[4], PP.H3 = res$summary[5],
             PP.H4 = res$summary[6])
}

coloc_res <- rbindlist(lapply(seq_len(nrow(reported)), function(i) {
  run_coloc(reported$pheno[i], reported$cell[i], reported$gene[i])
}), fill = TRUE)

coloc_res <- coloc_res[order(-PP.H4)]
fwrite(coloc_res, file.path(DIR_COLOC, "coloc_all_regions.csv"))

cat(sprintf("\nColocalization: %d regions evaluated | PP.H4 >= 0.50: %d | >= 0.75: %d\n",
            nrow(coloc_res), sum(coloc_res$PP.H4 >= 0.50), sum(coloc_res$PP.H4 >= 0.75)))


# ---------------------------------------------------------------------
# Step 6. Colocalization parameter sensitivity
#
# The lead variant is held fixed. Two parameters are varied:
#   window : lead +/- 100, 200, 500 kb, without the gene +/- 100 kb truncation
#   p12    : 1e-4 (default), 1e-5
#
# Running this step requires the pre-extracted regional files produced by
# extract_regions.py (see that script for the extraction step). Extraction
# is separated because the full eQTL tables exceed 500 M lines.
# ---------------------------------------------------------------------

sens_dir <- file.path(PROJ, "output", "coloc_sensitivity")
if (dir.exists(sens_dir)) {

  SETTINGS <- data.table(
    setting = c("original", "w100", "w200", "w500", "p12_1e5"),
    win     = c(200000, 100000, 200000, 500000, 200000),
    p12     = c(1e-4, 1e-4, 1e-4, 1e-4, 1e-5),
    trunc   = c(TRUE, FALSE, FALSE, FALSE, FALSE))

  sens_all <- rbindlist(lapply(seq_len(nrow(coloc_res)), function(i) {

    ph <- coloc_res$pheno[i]; cl <- coloc_res$cell[i]; gn <- coloc_res$gene[i]
    ld <- fread(file.path(sens_dir, "lead.tsv"))
    lp <- ld$lead_pos[ld$cell == cl & ld$gene == gn]
    if (length(lp) == 0) return(NULL)
    lead_pos <- lp[1]

    q <- fread(file.path(sens_dir, sprintf("eqtl_%s.tsv", cl)))
    q <- q[GENE == gn]
    if (nrow(q) == 0) return(NULL)
    q[, varbeta := se^2]
    q <- q[!duplicated(RSID)]
    q[, MAF := pmin(A2_FREQ_ONEK1K, 1 - A2_FREQ_ONEK1K)]
    q <- q[MAF > 0 & MAF < 1 & !is.na(MAF)]

    g <- fread(file.path(sens_dir, sprintf("gwas_%s.tsv", ph)))
    g <- g[rsids %in% q$RSID]
    g <- g[!duplicated(rsids)]
    g[, varbeta := sebeta^2]
    g[, MAF := pmin(af_alt, 1 - af_alt)]
    g <- g[MAF > 0 & MAF < 1 & !is.na(MAF)]
    if (nrow(g) == 0) return(NULL)

    pos <- gene_pos[Gene == gn]
    nc <- PHENO$ncase[PHENO$pheno == ph]
    nt <- PHENO$ntotal[PHENO$pheno == ph]

    rbindlist(lapply(seq_len(nrow(SETTINGS)), function(s) {
      st <- SETTINGS[s]
      if (st$trunc) {
        pool <- q[POS >= pos$Start[1] - COLOC_WIN_GENE & POS <= pos$End[1] + COLOC_WIN_GENE]
        qtl  <- pool[POS > lead_pos - st$win & POS < lead_pos + st$win]
      } else {
        qtl <- q[POS > lead_pos - st$win & POS < lead_pos + st$win]
      }
      same <- intersect(qtl$RSID, g$rsids)
      if (length(same) < 2) return(NULL)
      qtl <- qtl[RSID %in% same][order(RSID)]
      gg  <- g[rsids %in% same][order(rsids)]

      r <- tryCatch({
        invisible(capture.output({
          v <- coloc.abf(
            dataset1 = list(snp = qtl$RSID, beta = qtl$beta, varbeta = qtl$varbeta,
                            N = N_EXP, MAF = qtl$MAF, type = "quant"),
            dataset2 = list(snp = gg$rsids, beta = gg$beta, varbeta = gg$varbeta,
                            N = nt, MAF = gg$MAF, s = nc / nt, type = "cc"),
            p1 = 1e-4, p2 = 1e-4, p12 = st$p12)
        }))
        v
      }, error = function(e) NULL)
      if (is.null(r)) return(NULL)

      data.table(pheno = ph, cell = cl, gene = gn, setting = st$setting,
                 nSNP = length(same), PP.H0 = r$summary[2], PP.H1 = r$summary[3],
                 PP.H2 = r$summary[4], PP.H3 = r$summary[5], PP.H4 = r$summary[6])
    }), fill = TRUE)
  }), fill = TRUE)

  fwrite(sens_all, file.path(sens_dir, "coloc_sensitivity_long.csv"))

  thr <- sens_all[, .(n_evaluable = .N,
                      ge50 = sum(PP.H4 >= 0.50),
                      ge60 = sum(PP.H4 >= 0.60),
                      ge75 = sum(PP.H4 >= 0.75),
                      ge80 = sum(PP.H4 >= 0.80),
                      med_nSNP = as.numeric(median(nSNP))), by = setting]
  fwrite(thr, file.path(sens_dir, "threshold_counts.csv"))
  print(thr)
}


# ---------------------------------------------------------------------
# Step 7. Cell-type enrichment
#
# For each cell type the fraction of tests reaching the reporting
# threshold is compared with the overall fraction using an exact
# binomial test. This tests whether any cell type contributes
# proportionally more signals than expected from its number of tests.
# ---------------------------------------------------------------------

enrich <- prim[, .(n_tests = .N,
                   n_hits  = sum(candidate, na.rm = TRUE)), by = cell]
overall_rate <- sum(enrich$n_hits) / sum(enrich$n_tests)

enrich[, rate := n_hits / n_tests]
enrich[, ratio := rate / overall_rate]
enrich[, p_value := mapply(function(h, n) binom.test(h, n, overall_rate)$p.value,
                           n_hits, n_tests)]
enrich[, p_adj := p.adjust(p_value, method = "bonferroni")]
enrich <- enrich[order(-ratio)]

fwrite(enrich, file.path(DIR_TAB, "celltype_enrichment.csv"))
print(enrich)

cat(sprintf("\nOverall reporting rate: %.4f | minimum raw p: %.3f | cells with p_adj < 0.05: %d\n",
            overall_rate, min(enrich$p_value), sum(enrich$p_adj < 0.05)))


# ---------------------------------------------------------------------
# Step 8. Supplementary tables
# ---------------------------------------------------------------------

fwrite(PHENO[, .(pheno, phenocode, ncase, ncontrol, ntotal)],
       file.path(DIR_TAB, "S1_endpoint_definitions.csv"))

fwrite(instruments[, .(SNP, id.exposure, chr.exposure, pos.exposure,
                       effect_allele.exposure, other_allele.exposure, eaf.exposure,
                       beta.exposure, se.exposure, pval.exposure, samplesize.exposure, F)],
       file.path(DIR_TAB, "S2_instruments.csv"))

fwrite(prim[, .(pheno, cell, gene, exposure, method, nsnp, b, se, pval, or,
                or_lci95, or_uci95, q_family, q_pooled, q_gene, q_panel,
                pass_nominal, pass_dir, pass_ple, candidate)],
       file.path(DIR_TAB, "S4_mr_all_estimates.csv"))

fwrite(reported[, .(pheno, cell, gene, exposure, method, nsnp, b, se, pval, or,
                    or_lci95, or_uci95, q_family, q_gene)],
       file.path(DIR_TAB, "S5_mr_reported.csv"))

fwrite(coloc_res, file.path(DIR_TAB, "S6_colocalization.csv"))
fwrite(steiger_all, file.path(DIR_TAB, "S7_steiger.csv"))
fwrite(enrich, file.path(DIR_TAB, "S8_celltype_enrichment.csv"))


# ---------------------------------------------------------------------
# Step 9. Figures
# ---------------------------------------------------------------------

## 9.1 Forest plot of reported associations
if (requireNamespace("forestploter", quietly = TRUE)) {
  library(forestploter); library(grid)
  d <- copy(reported)
  d[, label := paste(cell, gene, sep = " / ")]
  d[, ` ` := paste(rep(" ", 10), collapse = " ")]
  d[, `OR (95% CI)` := sprintf("%.3f (%.3f-%.3f)", or, or_lci95, or_uci95)]
  d[, p_disp := ifelse(pval < 0.001, "<0.001", sprintf("%.3f", pval))]
  tm <- forest_theme(base_size = 14, ci_pch = 16, ci_lwd = 1.5,
                     refline_gp = gpar(lty = "dashed", col = "grey20"))
  p <- forestploter::forest(
    d[, c("pheno", "label", "nsnp", "p_disp", " ", "OR (95% CI)")],
    est = d$or, lower = d$or_lci95, upper = d$or_uci95,
    ci_column = 6, ref_line = 1, theme = tm)
  pdf(file.path(DIR_TAB, "figure_forest.pdf"), width = 11, height = 9)
  print(p); dev.off()
}

## 9.2 Cell type - gene chord diagram
if (requireNamespace("circlize", quietly = TRUE)) {
  library(circlize)
  tab <- table(reported$cell, reported$gene)
  pdf(file.path(DIR_TAB, "figure_chord.pdf"), width = 7, height = 7)
  circos.clear()
  circos.par(start.degree = 270, gap.degree = 2)
  chordDiagram(tab, transparency = 0.3, annotationTrack = "grid",
               preAllocateTracks = 1,
               grid.col = setNames(rep("grey60", nrow(tab) + ncol(tab)),
                                   c(rownames(tab), colnames(tab))))
  circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
    circos.text(CELL_META$xcenter, CELL_META$ylim[1] - 0.1,
                CELL_META$sector.index, facing = "clockwise",
                niceFacing = TRUE, adj = c(0, 0.5), cex = 0.7)
  }, bg.border = NA)
  dev.off()
}

## 9.3 Locus comparison plots for colocalized regions
if (requireNamespace("locuscomparer", quietly = TRUE)) {
  library(locuscomparer)
  hits <- coloc_res[PP.H4 >= 0.50]
  for (i in seq_len(nrow(hits))) {
    ph <- hits$pheno[i]; cl <- hits$cell[i]; gn <- hits$gene[i]
    ## Inputs are prepared by extract_regions.py:
    ##   eqtl_<cell>.tsv  and  gwas_<pheno>.tsv
    f1 <- file.path(sens_dir, sprintf("eqtl_%s.tsv", cl))
    f2 <- file.path(sens_dir, sprintf("gwas_%s.tsv", ph))
    if (!file.exists(f1) || !file.exists(f2)) next
    p <- tryCatch(
      locuscompare(in_fn1 = f1, in_fn2 = f2, marker = gn,
                   snp_col1 = "RSID", snp_col2 = "rsids",
                   pval_col1 = "P_VALUE", pval_col2 = "pval",
                   title1 = sprintf("eQTL (%s)", cl),
                   title2 = sprintf("GWAS (%s)", ph)),
      error = function(e) NULL)
    if (is.null(p)) next
    pdf(file.path(DIR_TAB, sprintf("locuscompare_%s_%s_%s.pdf", gn, ph, cl)),
        width = 8, height = 4)
    print(p); dev.off()
  }
}

cat("\nPipeline finished.\n")
