#!/usr/bin/env Rscript
# Gene/transcript matrices (tximport) and within-study differential expression (DESeq2).
#  - Matrices: TPM and length-scaled counts (countsFromAbundance = "lengthScaledTPM"),
#    gene-level via tx2gene from the WBPS19 GFF3; transcript-level equivalents.
#  - DE: per study only (never pooled across studies); DESeqDataSetFromTximport with
#    original counts + average-transcript-length offsets; Wald tests; BH-adjusted p;
#    LFC shrinkage with ashr (works for arbitrary contrasts; apeglm needs coefficients).
#  - R3-19: every contrast also gets a Wald test against the fold-change threshold (lfcThreshold = 1,
#    altHypothesis = "greaterAbs": pvalue_lfc1, padj_lfc1, BH within the contrast) and the ashr s-value (svalue).
#    Existing columns keep their meaning: log2FC = ashr-shrunken LFC; padj = BH of the Wald test of LFC = 0.
#  - The paired scolex/bladder-wall design is a sensitivity analysis on an UNVERIFIED pairing (R3-20; see
#    manifest column pairing_unit_verified and results/expression/de_pairing_sensitivity.tsv).
# Usage: Rscript 04_tximport_deseq2.R <repo_root>
suppressPackageStartupMessages({ library(tximport); library(DESeq2) })
args <- commandArgs(TRUE); root <- if (length(args)) args[1] else "."
man <- read.delim(file.path(root, "manifests/rnaseq_samples.tsv"), check.names = FALSE, colClasses = "character")
man <- man[man$included == "yes", ]
sal <- file.path(root, "data/rnaseq/salmon", man$run, "quant.sf"); names(sal) <- man$run
missing <- !file.exists(sal)
if (any(missing)) { message("WARNING: no salmon output for: ", paste(man$run[missing], collapse = ",")); man <- man[!missing, ]; sal <- sal[!missing] }
t2g <- read.delim(file.path(root, "data/rnaseq/ref/tx2gene.tsv"))
out <- file.path(root, "results/expression"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
ord <- order(man$study, man$stage_group, man$condition, man$replicate); man <- man[ord, ]; sal <- sal[man$run]

wr <- function(m, f, idname) { df <- data.frame(id = rownames(m), round(m, 4), check.names = FALSE); names(df)[1] <- idname
  write.table(df, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE) }

g_ls <- tximport(sal, type = "salmon", tx2gene = t2g, countsFromAbundance = "lengthScaledTPM")
t_ls <- tximport(sal, type = "salmon", txOut = TRUE, countsFromAbundance = "lengthScaledTPM")
wr(g_ls$abundance, "salmon_gene_tpm.tsv", "gene_id"); wr(g_ls$counts, "salmon_gene_counts.tsv", "gene_id")
wr(t_ls$abundance, "salmon_transcript_tpm.tsv", "transcript_id"); wr(t_ls$counts, "salmon_transcript_counts.tsv", "transcript_id")
cat("matrices:", nrow(g_ls$abundance), "genes x", ncol(g_ls$abundance), "runs\n")
# salmon (default, no --keepDuplicates) collapses transcripts with identical sequence;
# the reads of a collapsed gene are reported under the retained gene ID.
dup <- read.delim(file.path(root, "data/rnaseq/index/salmon_wbps19_decoy/duplicate_clusters.tsv"))
dup <- dup[grepl("^TsM_", dup$RetainedRef), ]
names(dup) <- c("retained_gene_id", "collapsed_identical_gene_id")
write.table(dup, file.path(out, "salmon_collapsed_identical_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---------------- DE --------------------------------------------------------------
# ashr's fit was not bit-reproducible between runs for one contrast (POST_vs_EV_adjTA, |dLFC| <= 0.05, one call);
# fix the RNG and run single-threaded BLAS (OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1, see README) for reproducibility.
set.seed(20261211)
g_raw <- tximport(sal, type = "salmon", tx2gene = t2g, countsFromAbundance = "no")
sub_txi <- function(txi, keep) { for (k in c("abundance", "counts", "length")) txi[[k]] <- txi[[k]][, keep, drop = FALSE]; txi }
res_all <- list(); notes <- list()
run_contrasts <- function(dds, study, design_label, contrasts, paired = FALSE) {
  dds <- dds[rowSums(counts(dds) >= 10) >= min(table(dds$group)), ]
  dds <- DESeq(dds, quiet = TRUE)
  for (nm in names(contrasts)) {
    cc <- contrasts[[nm]]
    r <- results(dds, contrast = cc, alpha = 0.05)
    s <- lfcShrink(dds, contrast = cc, res = r, type = "ashr", quiet = TRUE)
    # R3-19 (added columns; the columns above are unchanged): Wald test against |LFC| > 1
    # (H0: |LFC| <= 1, DESeq2 lfcThreshold = 1, altHypothesis = "greaterAbs") and the ashr s-value
    r1 <- results(dds, contrast = cc, lfcThreshold = 1, altHypothesis = "greaterAbs", alpha = 0.05)
    sv <- lfcShrink(dds, contrast = cc, res = r, type = "ashr", quiet = TRUE, svalue = TRUE)
    stopifnot(identical(rownames(r1), rownames(r)), identical(rownames(sv), rownames(r)))
    res_all[[length(res_all) + 1]] <<- data.frame(study = study, contrast = nm, numerator = cc[2], denominator = cc[3],
      design = design_label, gene = rownames(r), baseMean = round(r$baseMean, 3), log2FC = round(s$log2FoldChange, 4),
      lfcSE = round(s$lfcSE, 4), log2FC_mle = round(r$log2FoldChange, 4), stat = round(r$stat, 4), pvalue = signif(r$pvalue, 4),
      padj = signif(r$padj, 4), lfc_shrinkage = "ashr", inference = "inferential (within-study, n>=3 per group)",
      pvalue_lfc1 = signif(r1$pvalue, 4), padj_lfc1 = signif(r1$padj, 4), svalue = signif(sv$svalue, 4), check.names = FALSE)
    cat(sprintf("%-32s %-40s n_genes=%d padj<0.05: %d (|LFC|>1: %d); padj_lfc1<0.05: %d\n", study, nm, nrow(r),
                sum(r$padj < 0.05, na.rm = TRUE), sum(r$padj < 0.05 & abs(s$log2FoldChange) > 1, na.rm = TRUE),
                sum(r1$padj < 0.05, na.rm = TRUE)))
  }
  invisible(dds)
}

# 1. In-vitro activation time course (GSE288552): 7 groups x 3 pools
st <- "CastanedaCarpio2025_activation"; k <- man$study == st
if (sum(k) >= 6) {
  cd <- man[k, ]; cd$group <- factor(gsub("[+]", "pos", gsub("-", "neg", cd$condition)))
  dds <- DESeqDataSetFromTximport(sub_txi(g_raw, cd$run), colData = data.frame(cd, row.names = cd$run), design = ~ group)
  G <- function(a, b) c("group", a, b)
  run_contrasts(dds, st, "~ group (7 levels: NC, PRE/EV/POST x TA+/-)", list(
    "PRE_TAneg_vs_NC" = G("PRE_TAneg", "NC"), "PRE_TApos_vs_NC" = G("PRE_TApos", "NC"),
    "EV_TAneg_vs_PRE_TAneg" = G("EV_TAneg", "PRE_TAneg"), "EV_TApos_vs_PRE_TApos" = G("EV_TApos", "PRE_TApos"),
    "POST_TAneg_vs_EV_TAneg" = G("POST_TAneg", "EV_TAneg"), "POST_TApos_vs_EV_TApos" = G("POST_TApos", "EV_TApos"),
    "POST_TAneg_vs_NC" = G("POST_TAneg", "NC"), "POST_TApos_vs_NC" = G("POST_TApos", "NC"),
    "TApos_vs_TAneg_at_PRE" = G("PRE_TApos", "PRE_TAneg"), "TApos_vs_TAneg_at_EV" = G("EV_TApos", "EV_TAneg"),
    "TApos_vs_TAneg_at_POST" = G("POST_TApos", "POST_TAneg")))
  # additive model on cultured samples: phase main effects adjusted for TA
  cc <- cd[cd$condition != "NC", ]; cc$phase <- factor(sub("_.*", "", cc$condition), levels = c("PRE", "EV", "POST"))
  cc$ta <- factor(cc$taurocholate, levels = c("TA-", "TA+"), labels = c("TAneg", "TApos")); cc$group <- cc$phase
  dds2 <- DESeqDataSetFromTximport(sub_txi(g_raw, cc$run), colData = data.frame(cc, row.names = cc$run), design = ~ ta + phase)
  run_contrasts(dds2, st, "~ ta + phase (cultured samples only; phase main effect adjusted for TA)", list(
    "EV_vs_PRE_adjTA" = c("phase", "EV", "PRE"), "POST_vs_EV_adjTA" = c("phase", "POST", "EV"),
    "POST_vs_PRE_adjTA" = c("phase", "POST", "PRE"), "TApos_vs_TAneg_adjPhase" = c("ta", "TApos", "TAneg")))
}

# 2. Cyst types (GSE266860): scolex / vesicular bladder wall / racemose bladder wall, n=3 each
st <- "Orrego2024_cysttypes"; k <- man$study == st
if (sum(k) >= 6) {
  cd <- man[k, ]; cd$group <- factor(cd$stage_group)
  dds <- DESeqDataSetFromTximport(sub_txi(g_raw, cd$run), colData = data.frame(cd, row.names = cd$run), design = ~ group)
  G <- function(a, b) c("group", a, b)
  run_contrasts(dds, st, "~ group (unpaired)", list(
    "racemose_vs_vesicular" = G("racemose_cyst_bladderwall", "vesicular_cyst_bladderwall"),
    "scolex_vs_vesicular" = G("scolex", "vesicular_cyst_bladderwall"),
    "racemose_vs_scolex" = G("racemose_cyst_bladderwall", "scolex")))
  # sensitivity: scolex vs bladder wall of the same cyst (pairing inferred from replicate numbers)
  cp <- cd[cd$pairing_unit != "", ]; cp$cyst <- factor(cp$pairing_unit); cp$group <- factor(cp$stage_group)
  ddsp <- DESeqDataSetFromTximport(sub_txi(g_raw, cp$run), colData = data.frame(cp, row.names = cp$run), design = ~ cyst + group)
  run_contrasts(ddsp, st, "~ cyst + group (paired by INFERRED cyst of origin; sensitivity analysis)", list(
    "scolex_vs_vesicular_paired" = G("scolex", "vesicular_cyst_bladderwall")))
}
de <- do.call(rbind, res_all)
de$inference[de$study == "Orrego2024_cysttypes" & grepl("racemose", de$contrast)] <-
  "inferential within study; NOTE host confounded (racemose from human surgery, vesicular/scolex from pigs); racemose r1 SRR28957005 carries ~12 % human reads; see de_racemose_sensitivity.tsv (host-decoy and leave-r1-out variants)"
de$inference[grepl("paired", de$contrast)] <- "sensitivity analysis; pairing inferred from replicate numbering and NOT verifiable from public records (R3-20); see de_pairing_sensitivity.tsv"
write.table(de, file.path(out, "de_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Studies where no inferential contrast is possible
nde <- data.frame(study = c("Sadlowski2021_egg", "Wang2021_methylome"),
  reason = c("Only 2 egg libraries; the 'proglottid' run SRR14668031 is genomic DNA (WGS), so there is no within-study comparator. No DE performed.",
             "Single RNA-seq library (n=1), no within-study comparator. No DE performed."))
write.table(nde, file.path(out, "de_not_performed.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("DE rows:", nrow(de), "\n"); writeLines(capture.output(sessionInfo()), file.path(out, "de_sessionInfo.txt"))
