#!/usr/bin/env Rscript
# Module 13, step 5: gene-level matrices per comparator species (as workflow/06_expression/04_tximport_deseq2.R):
#   tximport(type = "salmon", tx2gene from the WBPS19 GFF3, countsFromAbundance = "lengthScaledTPM")
#   -> results/xspecies_expression/<tag>_gene_tpm.tsv, <tag>_gene_counts.tsv (runs as columns, manifest order)
# Inference: only H. microstoma has >= 3 independent libraries per stage (4 eggs / 4 cysticercoids / 4 adults);
# for it a within-study DESeq2 (original counts + length offsets, Wald, BH, ashr shrinkage) is run:
#   oncosphere_in_egg vs cysticercoid, oncosphere_in_egg vs adult -> results/xspecies_expression/hmic_deseq2.tsv
# No test is run for tmul / egra (n = 1 per stage) or emul (n = 2 non-activated oncosphere libraries vs n = 1 for
# every other stage: a dispersion estimate from one pair of replicates is not a usable basis for a test).
# Usage: Rscript 05_tximport.R <repo_root>
suppressPackageStartupMessages({ library(tximport); library(DESeq2) })
args <- commandArgs(TRUE); root <- if (length(args)) args[1] else "."
set.seed(1)
man <- read.delim(file.path(root, "manifests/xspecies_samples.tsv"), check.names = FALSE, colClasses = "character")
out <- file.path(root, "results/xspecies_expression"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
wr <- function(m, f) { df <- data.frame(gene_id = rownames(m), round(m, 4), check.names = FALSE)
  write.table(df, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE) }
for (tag in c("tmul", "emul", "egra", "hmic")) {
  m <- man[man$species_tag == tag, ]
  sal <- file.path(root, "data/xspecies_expression/salmon", m$run, "quant.sf"); names(sal) <- m$run
  ok <- file.exists(sal)
  if (!all(ok)) message("WARNING ", tag, ": no salmon output for ", paste(m$run[!ok], collapse = ","))
  if (sum(ok) == 0) next
  m <- m[ok, ]; sal <- sal[ok]
  t2g <- read.delim(file.path(root, "data/xspecies_expression/ref", tag, "tx2gene.tsv"))
  g <- tximport(sal, type = "salmon", tx2gene = t2g, countsFromAbundance = "lengthScaledTPM")
  wr(g$abundance, paste0(tag, "_gene_tpm.tsv")); wr(g$counts, paste0(tag, "_gene_counts.tsv"))
  cat(tag, ":", nrow(g$abundance), "genes x", ncol(g$abundance), "runs\n")
  # salmon (no --keepDuplicates, as module 06) collapses identical transcript sequences; reads of a collapsed
  # gene are reported under the retained one. Genes absent from the matrix for this reason are listed here.
  dup <- read.delim(file.path(root, "data/xspecies_expression/index", paste0("salmon_", tag), "duplicate_clusters.tsv"))
  t2gv <- setNames(t2g$gene_id, t2g$transcript_id)
  dd <- data.frame(retained_transcript = dup$RetainedRef, retained_gene_id = unname(t2gv[dup$RetainedRef]),
                   collapsed_transcript = dup$DuplicateRef, collapsed_gene_id = unname(t2gv[dup$DuplicateRef]))
  dd$collapsed_gene_absent_from_matrix <- !(dd$collapsed_gene_id %in% rownames(g$abundance))
  write.table(dd, file.path(out, paste0(tag, "_salmon_collapsed_identical.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  if (tag == "hmic" && all(table(m$stage) >= 3)) {
    raw <- tximport(sal, type = "salmon", tx2gene = t2g, countsFromAbundance = "no")
    cd <- data.frame(run = m$run, stage = factor(m$stage, levels = c("oncosphere_in_egg", "cysticercoid", "adult")), row.names = m$run)
    dds <- DESeqDataSetFromTximport(raw, colData = cd, design = ~ stage)
    dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
    dds <- DESeq(dds, quiet = TRUE)
    res <- list()
    for (other in c("cysticercoid", "adult")) {
      cc <- c("stage", "oncosphere_in_egg", other)
      r <- results(dds, contrast = cc, alpha = 0.05)
      s <- lfcShrink(dds, contrast = cc, res = r, type = "ashr", quiet = TRUE)
      res[[other]] <- data.frame(gene_id = rownames(r), contrast = paste0("oncosphere_in_egg_vs_", other),
        baseMean = round(r$baseMean, 3), log2FC = round(s$log2FoldChange, 4), lfcSE = round(s$lfcSE, 4),
        log2FC_mle = round(r$log2FoldChange, 4), pvalue = signif(r$pvalue, 4), padj = signif(r$padj, 4),
        inference = "inferential (DESeq2 Wald, n = 4 vs 4 biological replicates, BH, ashr)")
      cat(sprintf("hmic %-36s tested=%d padj<0.05 & LFC>1: %d; padj<0.05 & LFC<-1: %d\n", paste0("onc_vs_", other), nrow(r),
          sum(r$padj < 0.05 & s$log2FoldChange > 1, na.rm = TRUE), sum(r$padj < 0.05 & s$log2FoldChange < -1, na.rm = TRUE)))
    }
    write.table(do.call(rbind, res), file.path(out, "hmic_deseq2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  }
}
writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo_05_tximport.txt"))
