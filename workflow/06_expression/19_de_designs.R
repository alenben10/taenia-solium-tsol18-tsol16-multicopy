#!/usr/bin/env Rscript
# Brief A, part 2 and part 3 (DE definitions and designs): R3-18, R3-19, R3-20, R3-21.
# Reads results/expression/de_results.tsv as written by 04_tximport_deseq2.R (with pvalue_lfc1 / padj_lfc1 / svalue).
# Sections (each writes its own table; run all with no section argument):
#   calls       R3-19  de_call_comparison.tsv: per contrast, calls under the old rule (Wald padj(LFC=0) < 0.05 AND
#                      |ashr LFC| >= 1), under padj_lfc1 < 0.05 (Wald test of |LFC| > 1) and under svalue < 0.005
#   activation  R3-18  activation_response.tsv + activation_response_definition.tsv
#   pairing     R3-20  de_pairing_sensitivity.tsv: unpaired vs paired scolex/bladder-wall under all 6 assignments
#   racemose    R3-21  de_racemose_sensitivity.tsv (+ de_racemose_sensitivity_genes.tsv): original vs host-augmented
#                      quantification x all replicates vs without racemose r1 (SRR28957005)
#   prerevision        de_results_vs_prerevision.tsv: numerical / text changes of de_results.tsv vs the pre-revision table
# Usage: Rscript 19_de_designs.R <repo_root> [section ...]
suppressPackageStartupMessages({ library(tximport); library(DESeq2) })
args <- commandArgs(TRUE); root <- if (length(args)) args[1] else "."
sections <- if (length(args) > 1) args[-1] else c("calls", "activation", "pairing", "racemose", "prerevision")
out <- file.path(root, "results/expression")
wr <- function(d, f) write.table(d, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
de <- read.delim(file.path(out, "de_results.tsv"), check.names = FALSE)
stopifnot(all(c("pvalue_lfc1", "padj_lfc1", "svalue") %in% names(de)))
old_call <- function(d) !is.na(d$padj) & d$padj < 0.05 & abs(d$log2FC) >= 1
lfc1_call <- function(d) !is.na(d$padj_lfc1) & d$padj_lfc1 < 0.05
sval_call <- function(d) !is.na(d$svalue) & d$svalue < 0.005
man <- read.delim(file.path(root, "manifests/rnaseq_samples.tsv"), check.names = FALSE, colClasses = "character")
t2g <- read.delim(file.path(root, "data/rnaseq/ref/tx2gene.tsv"))
master <- read.delim(file.path(root, "results/integrated/tsol_adhesome_master.tsv"), check.names = FALSE, colClasses = "character")
adh <- unique(master$gene_id[master$row_type == "adhesome_gene"])
surf <- unique(master$gene_id[master$row_type == "adhesome_gene" & master$surface_candidate == "yes"])
gsets <- list(genome = NULL, adhesome_356 = adh, surface_candidates_217 = surf)

# ------------------------------------------------------------------ R3-19
if ("calls" %in% sections) {
  rows <- lapply(split(de, de$contrast), function(d) {
    o <- old_call(d); l <- lfc1_call(d); s <- sval_call(d); s1 <- s & abs(d$log2FC) >= 1
    data.frame(study = d$study[1], contrast = d$contrast[1], design = d$design[1], genes_tested = nrow(d),
      old_rule_calls = sum(o), lfc1_test_calls = sum(l), svalue_calls = sum(s), svalue_and_absLFC_ge1_calls = sum(s1),
      old_and_lfc1 = sum(o & l), old_only_vs_lfc1 = sum(o & !l), lfc1_only_vs_old = sum(l & !o),
      old_lost_under_lfc1_pct = round(100 * sum(o & !l) / max(1, sum(o)), 1),
      old_and_svalue = sum(o & s), old_only_vs_svalue = sum(o & !s), svalue_only_vs_old = sum(s & !o),
      old_rule = "padj (Wald, H0 LFC=0, BH within contrast) < 0.05 AND |ashr-shrunken log2FC| >= 1",
      lfc1_rule = "padj_lfc1 (Wald, H0 |LFC| <= 1, altHypothesis greaterAbs, BH within contrast) < 0.05",
      svalue_rule = "ashr s-value < 0.005 (sign-error rate; no fold-change threshold)")
  })
  cc <- do.call(rbind, rows); cc <- cc[order(cc$study, cc$contrast), ]
  wr(cc, "de_call_comparison.tsv"); print(cc[, 1:12])
}

# ------------------------------------------------------------------ R3-18
if ("activation" %in% sections) {
  ACT6 <- c("PRE_TAneg_vs_NC", "PRE_TApos_vs_NC", "EV_TAneg_vs_PRE_TAneg", "EV_TApos_vs_PRE_TApos",
            "POST_TAneg_vs_EV_TAneg", "POST_TApos_vs_EV_TApos")
  TA3 <- c("TApos_vs_TAneg_at_PRE", "TApos_vs_TAneg_at_EV", "TApos_vs_TAneg_at_POST")
  OLD5 <- c("PRE_TAneg_vs_NC", "PRE_TApos_vs_NC", "EV_vs_PRE_adjTA", "POST_vs_EV_adjTA", "POST_vs_PRE_adjTA")
  act <- de[de$study == "CastanedaCarpio2025_activation", ]
  ALL15 <- unique(act$contrast); stopifnot(length(ALL15) == 15, all(c(ACT6, TA3, OLD5) %in% ALL15))
  genes <- sort(unique(act$gene))
  union_bh <- function(cset) {           # one BH over every gene x contrast test of the set
    d <- act[act$contrast %in% cset & !is.na(act$pvalue_lfc1), c("gene", "contrast", "log2FC", "pvalue_lfc1")]
    d$padj_union <- p.adjust(d$pvalue_lfc1, "BH"); d }
  summarise <- function(d, prefix) {
    sig <- d[d$padj_union < 0.05, ]
    best <- d[order(d$gene, d$padj_union), ]; best <- best[!duplicated(best$gene), ]
    up <- tapply(sig$contrast[sig$log2FC > 0], sig$gene[sig$log2FC > 0], paste, collapse = ";")
    dn <- tapply(sig$contrast[sig$log2FC < 0], sig$gene[sig$log2FC < 0], paste, collapse = ";")
    r <- data.frame(gene_id = genes)
    r[[paste0(prefix, "_tested_contrasts")]] <- as.integer(table(factor(d$gene, levels = genes)))
    r[[paste0(prefix, "_min_padj_union")]] <- signif(best$padj_union[match(genes, best$gene)], 4)
    r[[paste0(prefix, "_responsive")]] <- ifelse(is.na(r[[3]]), "not_tested", ifelse(r[[3]] < 0.05, "yes", "no"))
    u <- up[genes]; dd <- dn[genes]; u[is.na(u)] <- ""; dd[is.na(dd)] <- ""
    r[[paste0(prefix, "_direction")]] <- ifelse(u != "" & dd != "", "mixed", ifelse(u != "", "up", ifelse(dd != "", "down", "")))
    r[[paste0(prefix, "_up_contrasts")]] <- unname(u); r[[paste0(prefix, "_down_contrasts")]] <- unname(dd)
    r }
  a <- summarise(union_bh(ACT6), "activation"); t <- summarise(union_bh(TA3), "taurocholate")
  # companion: omnibus LRT ~group vs ~1 over the 7 activation groups (any change across the time course / TA)
  k <- man$included == "yes" & man$study == "CastanedaCarpio2025_activation"; cd <- man[k, ]
  cd$group <- factor(gsub("[+]", "pos", gsub("-", "neg", cd$condition)))
  sal <- file.path(root, "data/rnaseq/salmon", cd$run, "quant.sf"); names(sal) <- cd$run
  txi <- tximport(sal, type = "salmon", tx2gene = t2g, countsFromAbundance = "no")
  dds <- DESeqDataSetFromTximport(txi, colData = data.frame(cd, row.names = cd$run), design = ~ group)
  dds <- dds[rowSums(counts(dds) >= 10) >= min(table(dds$group)), ]
  dds <- DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE); lrt <- results(dds)
  a$lrt_7groups_padj <- signif(lrt$padj[match(a$gene_id, rownames(lrt))], 4)
  # old rules (module 08 definition, reproduced) on 5 and on all 15 contrasts
  oldflag <- function(cset) { d <- act[act$contrast %in% cset, ]; g <- unique(d$gene[old_call(d)]); ifelse(genes %in% g, "yes", "no") }
  a$old_rule_5contrasts <- oldflag(OLD5); a$old_rule_15contrasts <- oldflag(ALL15)
  res <- cbind(a, t[, -1])
  # statistics of the 6 activation contrasts, wide (shrunken LFC and padj_lfc1 within contrast)
  for (c in ACT6) { d <- act[act$contrast == c, ]; m <- match(res$gene_id, d$gene)
    res[[paste0("log2FC__", c)]] <- d$log2FC[m]; res[[paste0("padj_lfc1__", c)]] <- d$padj_lfc1[m] }
  res$in_adhesome_356 <- res$gene_id %in% adh; res$surface_candidate_217 <- res$gene_id %in% surf
  res$note <- "descriptive of an in-vitro culture series of pooled cysts (each library = 4 cysts; n = 3 pools per group); not a host-relevant stage call"
  wr(res, "activation_response.tsv")
  defn <- data.frame(
    item = c("flag", "contrast_set", "rationale_contrast_set", "test", "multiplicity", "direction", "taurocholate_flag",
             "companion", "old_rule_5", "old_rule_15", "replication_unit", "column_for_integration"),
    value = c("activation_responsive = yes if padj_union < 0.05 in >= 1 of the 6 successive-phase contrasts",
              paste(ACT6, collapse = ";"),
              "the six contrasts are the successive steps of the culture series (non-cultured -> 6 h -> 24-48 h -> 120 h) within each taurocholate arm; they describe activation over time without double-counting (POST vs NC and POST vs PRE are sums of steps), and they come from one model (~group, 7 levels) so that every test has the same dispersion estimates. Phase main effects of ~ta+phase are excluded because they assume no TA x phase interaction",
              "DESeq2 Wald test of H0 |log2FC| <= 1 (lfcThreshold = 1, altHypothesis = greaterAbs); column pvalue_lfc1 of de_results.tsv",
              "one Benjamini-Hochberg correction over all gene x contrast tests of the set (union-BH; genes passing the 04 count filter, non-NA p); FDR 0.05 over the set",
              "up / down / mixed from the sign of the ashr-shrunken log2FC in the contrasts with padj_union < 0.05",
              paste0("taurocholate_responsive: same test and union-BH over ", paste(TA3, collapse = ";"), " (TA+ vs TA- at each time); reported separately, not part of activation_responsive"),
              "lrt_7groups_padj: DESeq2 LRT ~group vs ~1 on the 21 activation libraries (any difference among the 7 groups); not used for the flag",
              paste0("old_rule_5contrasts: padj < 0.05 and |shrunken LFC| >= 1 in any of ", paste(OLD5, collapse = ";"), " (workflow/08_adhesome/60_expression_join.py; no multiplicity control across contrasts)"),
              "old_rule_15contrasts: the same rule over all 15 activation contrasts of de_results.tsv",
              "each library pools RNA of 4 cysts; n = 3 pools per group; source animals of the pools are not recorded in GEO; inference is to these culture pools",
              "integration (module 08/11) should read results/expression/activation_response.tsv columns activation_responsive (+ activation_direction) and taurocholate_responsive, keyed on gene_id, instead of recomputing from de_results.tsv"))
  wr(defn, "activation_response_definition.tsv")
  cnt <- do.call(rbind, lapply(names(gsets), function(s) { r <- if (is.null(gsets[[s]])) res else res[res$gene_id %in% gsets[[s]], ]
    n_set <- if (is.null(gsets[[s]])) length(genes) else length(gsets[[s]])
    data.frame(gene_set = s, n_genes_in_set = n_set, n_tested = nrow(r), old_rule_5contrasts = sum(r$old_rule_5contrasts == "yes"),
               old_rule_15contrasts = sum(r$old_rule_15contrasts == "yes"), new_activation_responsive = sum(r$activation_responsive == "yes"),
               new_up = sum(r$activation_direction == "up"), new_down = sum(r$activation_direction == "down"), new_mixed = sum(r$activation_direction == "mixed"),
               taurocholate_responsive = sum(r$taurocholate_responsive == "yes"), lrt_7groups_padj_lt_0.05 = sum(r$lrt_7groups_padj < 0.05, na.rm = TRUE)) }))
  wr(cnt, "activation_response_counts.tsv"); print(cnt)
}

# ------------------------------------------------------------------ helpers for cyst-type designs
cyst_txi <- function(qdir, runs, parasite_only = TRUE) {
  sal <- file.path(qdir, runs, "quant.sf"); names(sal) <- runs; stopifnot(all(file.exists(sal)))
  tximport(sal, type = "salmon", tx2gene = t2g, countsFromAbundance = "no")  # transcripts not in tx2gene (host) dropped
}
fit_contrasts <- function(txi, cd, design, contrasts, filt_min = NULL) {
  dds <- DESeqDataSetFromTximport(txi, colData = data.frame(cd, row.names = cd$run), design = design)
  m <- if (is.null(filt_min)) min(table(dds$group)) else filt_min
  dds <- dds[rowSums(counts(dds) >= 10) >= m, ]; dds <- DESeq(dds, quiet = TRUE)
  do.call(rbind, lapply(names(contrasts), function(nm) { cc <- contrasts[[nm]]
    r <- results(dds, contrast = cc, alpha = 0.05); s <- lfcShrink(dds, contrast = cc, res = r, type = "ashr", quiet = TRUE)
    r1 <- results(dds, contrast = cc, lfcThreshold = 1, altHypothesis = "greaterAbs", alpha = 0.05)
    data.frame(contrast = nm, gene = rownames(r), baseMean = r$baseMean, log2FC = s$log2FoldChange, padj = r$padj, padj_lfc1 = r1$padj) }))
}
cyst <- man[man$included == "yes" & man$study == "Orrego2024_cysttypes", ]
cyst$group <- factor(cyst$stage_group)

# ------------------------------------------------------------------ R3-20
if ("pairing" %in% sections) {
  sc <- cyst[cyst$stage_group == "scolex", ]; sc <- sc[order(sc$replicate), ]
  ve <- cyst[cyst$stage_group == "vesicular_cyst_bladderwall", ]; ve <- ve[order(ve$replicate), ]
  cp <- rbind(sc, ve); cp$group <- factor(cp$stage_group, levels = c("vesicular_cyst_bladderwall", "scolex"))
  txi <- cyst_txi(file.path(root, "data/rnaseq/salmon"), cp$run)
  G <- list(scolex_vs_vesicular = c("group", "scolex", "vesicular_cyst_bladderwall"))
  prim <- de[de$contrast == "scolex_vs_vesicular", ]   # primary: unpaired, ~group on all 9 cyst-type libraries
  variants <- list(list(name = "unpaired_9_libraries_primary", d = data.frame(contrast = "scolex_vs_vesicular", gene = prim$gene,
                   baseMean = prim$baseMean, log2FC = prim$log2FC, padj = prim$padj, padj_lfc1 = prim$padj_lfc1), assign = "", inferred = NA))
  variants[[2]] <- list(name = "unpaired_6_libraries", d = fit_contrasts(txi, cp, ~ group, G), assign = "", inferred = NA)
  perms <- list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
  for (p in perms) {
    # scolex rep i is paired with vesicular rep p[i]; vesicular rep j belongs to the cyst of the scolex rep i with p[i] == j
    q <- cp; q$cyst <- factor(c(paste0("c", 1:3), paste0("c", match(1:3, p))))
    lab <- paste0(sc$run, "~", ve$run[p], collapse = ";")
    variants[[length(variants) + 1]] <- list(name = "paired_~cyst+group", d = fit_contrasts(txi, q, ~ cyst + group, G),
                                             assign = lab, inferred = identical(p, c(1, 2, 3)))
  }
  ref_old <- prim$gene[old_call(prim)]; ref_l1 <- prim$gene[lfc1_call(prim)]
  rows <- lapply(variants, function(v) { d <- v$d
    o <- d$gene[old_call(d)]; l <- d$gene[lfc1_call(d)]
    so <- intersect(o, ref_old); sl <- intersect(l, ref_l1)
    sgn <- function(gs) { a <- d$log2FC[match(gs, d$gene)]; b <- prim$log2FC[match(gs, prim$gene)]; sum(sign(a) == sign(b)) }
    data.frame(design = v$name, assignment_scolex_to_bladderwall = v$assign, is_manifest_inferred_assignment = v$inferred,
               genes_tested = nrow(d), calls_old_rule = length(o), calls_lfc1 = length(l),
               overlap_old_with_primary = length(so), jaccard_old_with_primary = round(length(so) / max(1, length(union(o, ref_old))), 3),
               sign_agree_old_overlap = sgn(so), overlap_lfc1_with_primary = length(sl),
               jaccard_lfc1_with_primary = round(length(sl) / max(1, length(union(l, ref_l1))), 3), sign_agree_lfc1_overlap = sgn(sl),
               primary_calls_old_rule = length(ref_old), primary_calls_lfc1 = length(ref_l1)) })
  ps <- do.call(rbind, rows)
  ps$note <- "primary = unpaired; the true scolex/bladder-wall pairing is NOT stated in the paper, its supplement, GEO or BioSample (see de_pairing_evidence.tsv); paired fits have 2 residual df"
  wr(ps, "de_pairing_sensitivity.tsv"); print(ps[, 1:12])
}

# ------------------------------------------------------------------ R3-21
if ("racemose" %in% sections) {
  hq <- file.path(root, "data/rnaseq/host_decoy/salmon")
  if (!all(file.exists(file.path(hq, cyst$run, ".done")))) stop("host-decoy quantification incomplete; run 15_host_decoy_quant.sh")
  C3 <- list(racemose_vs_vesicular = c("group", "racemose_cyst_bladderwall", "vesicular_cyst_bladderwall"),
             scolex_vs_vesicular = c("group", "scolex", "vesicular_cyst_bladderwall"),
             racemose_vs_scolex = c("group", "racemose_cyst_bladderwall", "scolex"))
  R1 <- "SRR28957005"
  vars <- list()
  for (q in c("original_index", "host_augmented_index")) for (reps in c("all_replicates", "without_racemose_r1")) {
    cd <- if (reps == "all_replicates") cyst else cyst[cyst$run != R1, ]
    txi <- cyst_txi(if (q == "original_index") file.path(root, "data/rnaseq/salmon") else hq, cd$run)
    d <- fit_contrasts(txi, cd, ~ group, C3); d$quantification <- q; d$replicates <- reps; vars[[paste(q, reps)]] <- d
  }
  allg <- do.call(rbind, vars)
  # Import control (not written to the per-gene table): step 04 imports all 33 runs and then subsets, the variants above import
  # only the 8-9 cyst-type runs. tximport fills the length of a gene that has zero abundance in a run from the other IMPORTED
  # runs, so the two imports give different length offsets for such genes (3,493 genes for the 9 runs) and the fits differ by a
  # few calls. Importing all 33 runs as step 04 does must reproduce de_results.tsv exactly; this variant shows it.
  man33 <- man[man$included == "yes", ]
  txi33 <- cyst_txi(file.path(root, "data/rnaseq/salmon"), man33$run)
  for (k in c("abundance", "counts", "length")) txi33[[k]] <- txi33[[k]][, cyst$run, drop = FALSE]
  d33 <- fit_contrasts(txi33, cyst, ~ group, C3); d33$quantification <- "original_index_33run_import_as_step04"; d33$replicates <- "all_replicates"
  vars[["original_index_33run_import all_replicates"]] <- d33
  ref <- de[de$study == "Orrego2024_cysttypes" & de$contrast %in% names(C3), ]
  rows <- list()
  for (v in vars) for (cn in names(C3)) for (rule in c("padj_lt_0.05", "old_rule", "lfc1_test")) {
    d <- v[v$contrast == cn, ]; r <- ref[ref$contrast == cn, ]
    f <- switch(rule, padj_lt_0.05 = function(x) !is.na(x$padj) & x$padj < 0.05, old_rule = old_call, lfc1_test = lfc1_call)
    cv <- d$gene[f(d)]; cr <- r$gene[f(r)]; s <- intersect(cv, cr)
    sa <- sum(sign(d$log2FC[match(s, d$gene)]) == sign(r$log2FC[match(s, r$gene)]))
    rows[[length(rows) + 1]] <- data.frame(quantification = v$quantification[1], replicates = v$replicates[1], contrast = cn, rule = rule,
      n_libraries = if (v$replicates[1] == "all_replicates") 9 else 8, genes_tested = nrow(d), calls = length(cv),
      reference_calls_de_results = length(cr), reference_calls_surviving = length(s),
      surviving_pct = round(100 * length(s) / max(1, length(cr)), 1), sign_agree_surviving = sa, new_calls_not_in_reference = length(setdiff(cv, cr)))
  }
  rs <- do.call(rbind, rows)
  rs$note <- ifelse(grepl("racemose", rs$contrast), "racemose (human neurosurgery) vs pig-derived tissue: host fully confounded with cyst type; racemose r1 carries ~12 % human reads", "")
  rs$import_note <- ifelse(rs$quantification == "original_index_33run_import_as_step04",
    "re-fit with the import of step 04 (all 33 runs imported with tximport, then subset): must equal de_results.tsv (calls = reference calls = surviving)",
    "re-fit after importing only the cyst-type runs of this variant: tximport takes the length of a gene with zero abundance in a run from the other imported runs, so length offsets differ from the 33-run import of step 04 for such genes; this alone moves 0-6 calls per contrast and rule (compare original_index with original_index_33run_import_as_step04)")
  wr(rs, "de_racemose_sensitivity.tsv"); print(rs[rs$rule == "padj_lt_0.05", 1:11])
  allg$baseMean <- round(allg$baseMean, 2); allg$log2FC <- round(allg$log2FC, 4); allg$padj <- signif(allg$padj, 4); allg$padj_lfc1 <- signif(allg$padj_lfc1, 4)
  wr(allg[, c("quantification", "replicates", "contrast", "gene", "baseMean", "log2FC", "padj", "padj_lfc1")], "de_racemose_sensitivity_genes.tsv")
}
# ------------------------------------------------------------------ schema / numerical change vs the pre-revision table
# (fix-back wave 2) de_results.tsv now vs the module as of 2026-12-11 (snapshot with md5 in
# data/rnaseq/egg_calibration/prerevision_snapshot/; override with env PREREV_DE=<path>). Per contrast: genes, max |difference| and
# number of genes changed for every pre-existing numeric column, old-rule calls, and whether the text columns changed.
if ("prerevision" %in% sections) {
  f0 <- Sys.getenv("PREREV_DE", file.path(root, "data/rnaseq/egg_calibration/prerevision_snapshot/de_results.prerevision.tsv.gz"))
  old <- read.delim(if (grepl("[.]gz$", f0)) gzfile(f0) else f0, check.names = FALSE)
  num <- c("baseMean", "log2FC", "lfcSE", "log2FC_mle", "stat", "pvalue", "padj")
  txt <- c("study", "numerator", "denominator", "design", "lfc_shrinkage")
  rows <- lapply(union(unique(old$contrast), unique(de$contrast)), function(cn) {
    o <- old[old$contrast == cn, ]; n <- de[de$contrast == cn, ]; m <- match(o$gene, n$gene)
    r <- data.frame(contrast = cn, n_genes_prerevision = nrow(o), n_genes_now = nrow(n), same_genes = setequal(o$gene, n$gene))
    for (c in num) { a <- o[[c]]; b <- n[[c]][m]; d <- abs(a - b); ch <- (is.na(a) != is.na(b)) | (!is.na(d) & d > 0)
      r[[paste0("max_abs_diff_", c)]] <- if (all(is.na(d))) 0 else max(d, na.rm = TRUE); r[[paste0("n_genes_", c, "_changed")]] <- sum(ch) }
    r$old_rule_calls_prerevision <- sum(old_call(o)); r$old_rule_calls_now <- sum(old_call(n))
    r$other_text_columns_identical <- all(sapply(txt, function(c) identical(as.character(o[[c]]), as.character(n[[c]][m]))))
    r$inference_changed <- !identical(unique(o$inference), unique(n$inference))
    r$inference_prerevision <- paste(unique(o$inference), collapse = " | "); r$inference_now <- paste(unique(n$inference), collapse = " | ")
    r })
  pv <- do.call(rbind, rows)
  pv$note <- paste0("pre-revision table: ", basename(f0), "; new columns pvalue_lfc1, padj_lfc1, svalue are not compared (did not exist)")
  wr(pv, "de_results_vs_prerevision.tsv"); print(pv[, c("contrast", "max_abs_diff_log2FC", "n_genes_log2FC_changed", "max_abs_diff_padj", "old_rule_calls_prerevision", "old_rule_calls_now", "inference_changed")])
}
writeLines(capture.output(sessionInfo()), file.path(out, "de_designs_sessionInfo.txt"))
