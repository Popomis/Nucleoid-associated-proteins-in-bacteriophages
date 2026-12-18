#!/usr/bin/env Rscript
###############################################################################
############################################################################################
# Script by Pauline Misson
# Created on: 25 November 2025
# Title: Site_diversity.R
########################################################################################################################################################################################

# Goal:
  # Phage vs bacterial site diversity for Lsr2, HU and Hc1.
  # Phage and bacterial sequences are compared after alignment using mafft
  # For each NAP, a bacterial sequence is taken as reference
  # Residues en phage and other bacterial sequences are analysed only when aligned with residues from the reference
  # Residues outside of these positions are considered as insertions
  # Because entropy estimates scale with sample size, bacterial entropy estimates are rarefied by randomly sampling 5,000 subsets of bacterial sequences, each matching the size of the corresponding phage dataset for this position. The resulting entropy estimates are averaged

# Produces
  # 1 A4 page for each NAP (X_site_diversity.pdf / X_site_diversity.png) made of 8 panels:
    # Panel 1: Schematic representation of the reference protein including domains and amino acids important for its function
    # Panel 2: Summary of the results in the panels below: conserved amino acids, amino acids phage-specific and amino acids absent from phage sequences
    # Panel 3: Site diversity: Shannon diversity ratio (Hphage/Hbacteria, rarefied)
    # Panel 4: Proportion of phage residues not found in bacterial sequences
    # Panel 5: 1-Jaccard containment (type of amino acids found in phage sequences but abscent from bacterial sequences)
    # Panel 6: Shannon entropy (red line: phage sequences / blue line: bacterial sequences)
    # Panel 7: Occupancy: fraction of sequences with a residue at each position (red line: phage sequences / blue line: bacterial sequences)
    # Panel 8: Insertions: fraction of sequences with an insertion before residue i. The associated colour gradient describes the median length of these insertions (top: analysis for phage sequences, bottom: analysis for bacterial sequences)

  # 1 A4 page with the 3 NAPs (site_diversity_three_families_A4.pdf / site_diversity_three_families_A4.png) made of 5 panels for each NAP:
    # Panel 1: Schematic representation of the reference protein including domains and amino acids important for its function
    # Panel 2: Site diversity: Shannon diversity ratio (Hphage/Hbacteria, rarefied)
    # Panel 3: 1-Jaccard containment (type of amino acids found in phage sequences but abscent from bacterial sequences)
    # Panel 4: Occupancy: fraction of sequences with a residue at each position (red line: phage sequences / blue line: bacterial sequences)
    # Panel 5: Insertions: fraction of sequences with an insertion before residue i. The associated colour gradient describes the median length of these insertions (top: analysis for phage sequences, bottom: analysis for bacterial sequences)


# PARAMETERS
###############################################################################

rm(list = ls())

# Libraries
  suppressPackageStartupMessages({
    library(ggplot2); library(patchwork); library(ggrepel)
  })
  if (utils::packageVersion("ggplot2") < "3.4.0")
    stop("ggplot2 >= 3.4.0 is required (the figures use the `linewidth` aesthetic)")

# Inputs and settings
  # Directories
    root     <- "/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/DBProka_JGLRI_final"
    pipeline <- file.path(root, "site_diversity_pipeline")

  # Analysis settings, applied to all three families
    n_rep          <- 5000   # permutations; must exceed ~20 x the number of residues
    sig_q          <- 0.05   # Benjamini-Hochberg significance
    cons_freq      <- 0.90   # "conserved in both": dominant amino acid frequency
    min_phage_seqs <- 3      # "phage-specific": minimum phage sequences carrying it
    del_occ        <- 0.10   # "absent in phage": residue in fewer than this fraction
    min_ins_diff   <- 0.10   # insertion effect size: difference in fractions
    min_ins_ratio  <- 2      # insertion effect size: ratio of fractions
    min_occ_insert <- 2      # minimum sequences with a residue to use an insertion column
    n_label        <- 6      # automatic labels per panel
    show_null95    <- FALSE  # also draw the uncorrected 95th-percentile band
    seed           <- 42

    families <- list(
      Lsr2 = list(
        label     = "M. tuberculosis Lsr2",
        reference = "NP_218114.1@GCF_000195955.2",
        aln       = file.path(root, "Lsr2/Lsr2_DBProka_JGLRI_Proteins_aligned.faa"),
        phage     = file.path(root, "Lsr2/Lsr2_JGLRI_Proteins.faa"),
        bact      = file.path(root, "Lsr2/Lsr2_DBProka_Proteins.faa"),
        reduced   = NA,                       # reduce in R (small alignment)
        domains   = file.path(pipeline, "annotations/Lsr2_domains.tsv"),
        residues  = file.path(pipeline, "annotations/Lsr2_residues.tsv"),
        regions   = NA,
        structure = file.path(root, "Lsr2/Site_diversity_phage_vs_bacteria_v4/structures/Lsr2_AF3_homodimer.cif"),
        chains    = "A,B",                    # chains carrying the values
        other     = NA,                        # chains shown neutral grey
        offset    = 0),
      HU = list(
        label     = "E. coli HU-alpha",
        reference = "UHR07414.1@GCA_021307345.1",
        aln       = file.path(root, "HU/HU_DBProka_JGLRI_Proteins_aligned.faa"),
        phage     = file.path(root, "HU/HU_JGLRI_Proteins.faa"),
        bact      = file.path(root, "HU/HU_DBProka_Proteins.faa"),
        reduced   = file.path(root, "HU/Site_diversity_phage_vs_bacteria/intermediate"),
        domains   = file.path(pipeline, "annotations/HU_domains.tsv"),
        residues  = file.path(pipeline, "annotations/HU_residues.tsv"),
        regions   = file.path(pipeline, "annotations/HU_regions.tsv"),
        structure = file.path(root, "HU/Site_diversity_phage_vs_bacteria/structures/HUa_Ecoli_P0ACF0_HUb_P0ACF4_Heterodimer_AF3.cif"),
        chains    = "A",                      # HU-alpha only
        other     = "B",                      # HU-beta neutral
        offset    = 0),
      Hc1 = list(
        label     = "C. trachomatis Hc1 (HctA)",
        reference = "WP_009872121.1@GCF_000012125.1",
        aln       = file.path(root, "Hc1/Hc1_DBProka_JGLRI_Proteins_aligned.faa"),
        phage     = file.path(root, "Hc1/Hc1_JGLRI_Proteins.faa"),
        bact      = file.path(root, "Hc1/Hc1_DBProka_Proteins.faa"),
        reduced   = NA,                       # whole dataset, reduced in R
        domains   = file.path(pipeline, "annotations/Hc1_domains.tsv"),
        residues  = NA,                        # no published point mutations
        regions   = file.path(pipeline, "annotations/Hc1_regions.tsv"),
        structure = file.path(root, "Hc1/Site_diversity_phage_vs_bacteria/structures/Hc1_AF3_monomer_WP_009872121.cif"),
        chains    = "A",
        other     = NA,
        offset    = 0)
    )
  # Output
    out_root <- file.path(pipeline, "Last_version_all_NAPs", "results")
  
###############################################################################
    
aa20 <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
read_tsv_opt <- function(p) if (length(p) == 0 || is.na(p) || !file.exists(p)) NULL else
  read.delim(p, stringsAsFactors = FALSE, comment.char = "")

# 1. Input: either read the reduced files, or reduce the alignment here
  read_fasta <- function(path) {
    x <- readLines(path, warn = FALSE)
    h <- grep("^>", x)
    nm <- sub("^>\\s*", "", x[h]); nm <- sub("\\s.*$", "", nm)
    start <- h + 1; end <- c(h[-1] - 1, length(x))
    seqs <- vapply(seq_along(h), function(i)
      if (start[i] > end[i]) "" else paste(x[start[i]:end[i]], collapse = ""), "")
    setNames(toupper(seqs), nm)
  }
  
  reduce_in_R <- function(cfg) {
    sz <- file.size(cfg$aln) / 1e6
    if (sz > 80) stop(cfg$label, ": the alignment is ", round(sz), " MB. Reduce it with ",
                      "reduce_alignment.py first and point `reduced` at the output directory.")
    aln <- read_fasta(cfg$aln)
    if (!cfg$reference %in% names(aln)) stop("reference not found in ", cfg$aln)
    phage <- names(read_fasta(cfg$phage)); bact <- names(read_fasta(cfg$bact))
    grp <- ifelse(names(aln) %in% phage, "phage",
           ifelse(names(aln) %in% bact, "bacteria", NA))
    keep <- !is.na(grp); aln <- aln[keep]; grp <- grp[keep]
  
    ref <- strsplit(read_fasta(cfg$aln)[[cfg$reference]], "")[[1]]
    is_ref <- ref != "-" & ref != "."
    ncol_a <- length(ref); L <- sum(is_ref); refc <- which(is_ref)
    ref_cum <- cumsum(is_ref)
    anchor <- rev(cummin(rev(ifelse(is_ref, ref_cum, Inf))))   # next reference residue
    anchor[is.infinite(anchor)] <- L
    ins_cols <- which(!is_ref)
  
    M <- do.call(rbind, strsplit(aln, ""))                      # sequences x columns
    if (ncol(M) != ncol_a) stop("the alignment is ragged: not all rows have ", ncol_a, " columns")
    code <- matrix(match(M, aa20), nrow(M))                     # NA = gap or ambiguous
    refM <- code[, refc, drop = FALSE]; refM[is.na(refM)] <- 21L
    nongap <- !is.na(code)
  
    insL <- matrix(0L, nrow(M), L)
    if (length(ins_cols) > 0) {
      anc <- factor(anchor[ins_cols], levels = sort(unique(anchor[ins_cols])))
      tmp <- rowsum(t(nongap[, ins_cols, drop = FALSE] * 1L), anc, reorder = TRUE)
      insL[, as.integer(rownames(tmp))] <- t(tmp)
    }
    colcounts <- function(rows) {
      if (length(ins_cols) == 0) return(matrix(0L, 20, 0))
      cc <- code[rows, ins_cols, drop = FALSE]
      t(vapply(1:20, function(s) colSums(cc == s, na.rm = TRUE), numeric(length(ins_cols))))
    }
    list(refM = refM, grp = grp, insL = insL, L = L,
         ref_aa = aa20[pmax(match(ref[refc], aa20), 1)],
         icp = colcounts(which(grp == "phage")), icb = colcounts(which(grp == "bacteria")),
         ins_anchor = anchor[ins_cols], ncol_aln = ncol_a)
  }
  
  read_reduced <- function(dir) {
    mt <- read.delim(file.path(dir, "meta.txt"), header = FALSE, stringsAsFactors = FALSE, quote = "")
    meta <- setNames(as.list(mt$V2), mt$V1); L <- as.integer(meta$L)
    rc <- read.delim(file.path(dir, "ref_cols.tsv"), header = FALSE,
                     col.names = c("id", "group", "seq"), colClasses = "character")
    refM <- matrix(21L, nrow(rc), L)
    ch <- do.call(rbind, strsplit(rc$seq, "")); idx <- match(ch, aa20)
    refM[!is.na(idx)] <- idx[!is.na(idx)]
    il <- read.delim(file.path(dir, "ins_counts.tsv"), header = FALSE,
                     col.names = c("id", "counts"), colClasses = "character")
    insL <- matrix(as.integer(unlist(strsplit(il$counts[match(rc$id, il$id)], ","))),
                   nrow = nrow(rc), byrow = TRUE)
    list(refM = refM, grp = rc$group, insL = insL, L = L,
         ref_aa = strsplit(as.character(meta$ref_seq), "")[[1]],
         icp = as.matrix(read.delim(file.path(dir, "ins_colcounts_phage.tsv"), row.names = 1)),
         icb = as.matrix(read.delim(file.path(dir, "ins_colcounts_bacteria.tsv"), row.names = 1)),
         ins_anchor = read.delim(file.path(dir, "ins_cols.tsv"))$anchor,
         ncol_aln = as.integer(meta$ncol))
  }

# 2. The analysis for one family
  run_family <- function(name, cfg) {
    cat("\n==========", name, "==========\n")
    set.seed(seed)
    dat <- if (is.na(cfg$reduced)) {
      cat("Reducing the alignment in R...\n"); reduce_in_R(cfg)
    } else {
      cat("Reading reduced files from", cfg$reduced, "\n"); read_reduced(cfg$reduced)
    }
    refM <- dat$refM; grp <- dat$grp; insL <- dat$insL; L <- dat$L
    out_dir <- file.path(out_root, name); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    iP <- which(grp == "phage"); iB <- which(grp == "bacteria")
    nP <- length(iP); nB <- length(iB); k <- min(nP, nB)
    cat("Sequences:", length(grp), "| phage:", nP, "| bacteria:", nB,
        "|", L, "reference residues of", dat$ncol_aln, "alignment columns\n")
    if (n_rep < 20 * L) warning(name, ": n_rep is low for ", L, " positions")
  
    cnt <- function(rows) { nr <- length(rows)
      matrix(tabulate(as.vector(refM[rows, , drop = FALSE]) + 21L * rep(0:(L - 1), each = nr),
                      21L * L), 21L, L) }
    H_from  <- function(cm) { cm <- cm[1:20, , drop = FALSE]; nn <- colSums(cm)
      p <- sweep(cm, 2, nn, "/"); h <- -colSums(ifelse(p > 0, p * log2(p), 0)); h[nn == 0] <- NA; h }
    # rows = 1:20 keeps residues only (reference columns); 1:21 counts gaps as a
    # state as well, which is what insertion columns need
    pu_from  <- function(cA, cB, rows = 1:20) { a <- cA[rows, , drop = FALSE]; b <- cB[rows, , drop = FALSE]
      nn <- colSums(a); v <- colSums(a * (b == 0)) / nn; v[nn == 0] <- NA; v }
    nov_from <- function(cA, cB, rows = 1:20) { a <- cA[rows, , drop = FALSE]; b <- cB[rows, , drop = FALSE]
      t <- colSums(a > 0); v <- colSums(a > 0 & b == 0) / t; v[t == 0] <- NA; v }
  
    cP <- cnt(iP); cB <- cnt(iB)
    H_phage <- H_from(cP); H_bact_all <- H_from(cB)
    pu_obs <- pu_from(cP, cB); nov_obs <- nov_from(cP, cB)
    fp <- sweep(cP[1:20, ], 2, colSums(cP[1:20, ]), "/")
    fb <- sweep(cB[1:20, ], 2, colSums(cB[1:20, ]), "/")
    bc_obs <- colSums(abs(fp - fb)) / colSums(fp + fb)
  
    cat("Running", n_rep, "permutations over", L, "reference columns...\n")
    t0 <- Sys.time()
    H_sub <- null_pu <- null_nv <- matrix(NA_real_, n_rep, L)
    for (r in seq_len(n_rep)) {
      g <- sample(iB, k); cg <- cnt(g); cres <- cB - cg
      H_sub[r, ] <- H_from(cg)
      null_pu[r, ] <- pu_from(cg, cres); null_nv[r, ] <- nov_from(cg, cres)
    }
    cat("  ", round(difftime(Sys.time(), t0, units = "s")), "s\n")
    ge <- function(nullm, obs) { o <- matrix(obs, nrow(nullm), length(obs), byrow = TRUE)
      ok <- !is.na(nullm) & !is.na(o); (1 + colSums(nullm >= o & ok)) / (1 + colSums(ok)) }
    pu_q <- p.adjust(ge(null_pu, pu_obs), "BH"); nov_q <- p.adjust(ge(null_nv, nov_obs), "BH")
    qq <- function(m, pr) apply(m, 2, quantile, pr, na.rm = TRUE, names = FALSE)
    pu_95 <- qq(null_pu, 0.95); pu_corr <- qq(null_pu, 1 - sig_q / L)
    nov_95 <- qq(null_nv, 0.95); nov_corr <- qq(null_nv, 1 - sig_q / L)
    H_bact_sub <- colMeans(H_sub, na.rm = TRUE); H_bact_sub[is.nan(H_bact_sub)] <- NA
    shannon_ratio <- ifelse(is.na(H_phage) | is.na(H_bact_sub), NA,
                     ifelse(H_bact_sub == 0, ifelse(H_phage > 0, Inf, NA), H_phage / H_bact_sub))
    dom <- function(cm) { a <- cm[1:20, , drop = FALSE]; nn <- colSums(a)
      list(aa = ifelse(nn > 0, aa20[apply(a, 2, which.max)], NA),
           freq = ifelse(nn > 0, apply(a, 2, max) / nn, NA)) }
    dP <- dom(cP); dB <- dom(cB)
  
    rr <- data.frame(ref_pos = 1:L, struct_pos = (1:L) + cfg$offset, ref_aa = dat$ref_aa,
      n_phage_res = colSums(cP[1:20, ]), n_bact_res = colSums(cB[1:20, ]),
      occ_phage = colSums(cP[1:20, ]) / nP, occ_bact = colSums(cB[1:20, ]) / nB,
      H_phage, H_bact_all, H_bact_sub, shannon_ratio,
      prop_unique = pu_obs, prop_unique_q = pu_q,
      prop_unique_null95 = pu_95, prop_unique_null_corrected = pu_corr,
      novelty = nov_obs, novelty_q = nov_q,
      novelty_null95 = nov_95, novelty_null_corrected = nov_corr, bray_curtis = bc_obs,
      dom_aa_phage = dP$aa, dom_freq_phage = dP$freq,
      dom_aa_bact = dB$aa, dom_freq_bact = dB$freq, stringsAsFactors = FALSE)
    rr$label <- paste0(rr$ref_aa, rr$struct_pos)
  
    # insertion columns -> per-anchor means (gaps counted as a state)
    icp <- dat$icp; icb <- dat$icb
    use_ins <- (colSums(icp) + colSums(icb)) >= min_occ_insert
    icp_g <- rbind(icp, nP - colSums(icp)); icb_g <- rbind(icb, nB - colSums(icb))
    pu_ins <- pu_from(icp_g, icb_g, 1:21); nov_ins <- nov_from(icp_g, icb_g, 1:21)
    f_anchor <- factor(dat$ins_anchor[use_ins], levels = 1:L)
    rr$prop_unique_ins_mean <- as.numeric(tapply(pu_ins[use_ins],  f_anchor, mean, na.rm = TRUE))
    rr$novelty_ins_mean     <- as.numeric(tapply(nov_ins[use_ins], f_anchor, mean, na.rm = TRUE))
    rr$n_insert_cols        <- as.numeric(table(f_anchor))
    rr[rr$n_insert_cols == 0, c("prop_unique_ins_mean", "novelty_ins_mean")] <- NA
  
    ins_summary <- function(rows) { m <- insL[rows, , drop = FALSE]
      list(frac = colMeans(m > 0),
           med = apply(m, 2, function(v) if (any(v > 0)) median(v[v > 0]) else NA),
           max = apply(m, 2, max)) }
    sP <- ins_summary(iP); sB <- ins_summary(iB)
    rr$ins_frac_phage <- sP$frac; rr$ins_median_len_phage <- sP$med; rr$ins_max_len_phage <- sP$max
    rr$ins_frac_bact  <- sB$frac; rr$ins_median_len_bact  <- sB$med; rr$ins_max_len_bact  <- sB$max
    a <- colSums(insL[iP, , drop = FALSE] > 0); b <- nP - a
    cc <- colSums(insL[iB, , drop = FALSE] > 0); d <- nB - cc
    rr$ins_n_phage <- a; rr$ins_n_bact <- cc
    rr$ins_p <- mapply(function(a, b, c, d) fisher.test(matrix(c(a, b, c, d), 2))$p.value, a, b, cc, d)
    rr$ins_q <- p.adjust(rr$ins_p, "BH")
    big <- (rr$ins_frac_phage - rr$ins_frac_bact) >= min_ins_diff &
           rr$ins_frac_phage >= min_ins_ratio * rr$ins_frac_bact
    rr$ins_enriched <- ifelse(rr$ins_q >= sig_q, "not significant",
                       ifelse(rr$ins_frac_phage > rr$ins_frac_bact,
                              ifelse(big, "phage", "phage (small effect)"), "bacteria"))
    rr$ins_frac_phage_sig <- ifelse(rr$ins_enriched == "phage", rr$ins_frac_phage, NA)
  
    rr$conserved_both <- !is.na(rr$dom_aa_phage) & rr$dom_aa_phage == rr$dom_aa_bact &
      rr$dom_freq_phage >= cons_freq & rr$dom_freq_bact >= cons_freq & rr$occ_phage >= del_occ
    rr$n_phage_unique <- round(rr$prop_unique * rr$n_phage_res)
    rr$phage_specific <- !is.na(rr$prop_unique_q) & rr$prop_unique_q < sig_q &
      rr$n_phage_unique >= min_phage_seqs
    rr$prop_unique_sig <- ifelse(rr$phage_specific, rr$prop_unique, NA)
    rr$absent_in_phage <- rr$occ_phage < del_occ
    rr$low_coverage <- rr$occ_phage < del_occ
    rr$category <- ifelse(rr$phage_specific, "Phage-specific",
                   ifelse(rr$conserved_both, "Conserved in both",
                   ifelse(rr$absent_in_phage, "Absent in phage", "Other")))
  
    dom_tbl <- read_tsv_opt(cfg$domains); lit <- read_tsv_opt(cfg$residues)
    reg <- read_tsv_opt(cfg$regions)
    if (is.null(dom_tbl)) dom_tbl <- data.frame(name = paste0(cfg$label, " (1-", L, ")"),
                                                start = 1, end = L, stringsAsFactors = FALSE)
    if (is.null(dom_tbl$colour)) dom_tbl$colour <-
      c("#3B7DB8", "#E1A23B", "#A8A8A8", "#7B3294", "#4DAF4A")[(seq_len(nrow(dom_tbl)) - 1) %% 5 + 1]
    dom_tbl$legend <- sub("^Outside InterPro domains.*", "Outside InterPro domains", dom_tbl$name)
    if (is.null(lit)) lit <- data.frame(position = integer(0), role = character(0), stringsAsFactors = FALSE)
    if (is.null(reg)) reg <- data.frame(start = integer(0), end = integer(0), role = character(0),
                                        stringsAsFactors = FALSE)
    reg_pos <- if (nrow(reg) > 0) unlist(Map(seq, reg$start, reg$end)) else integer(0)
    rr$literature <- rr$ref_pos %in% lit$position | rr$ref_pos %in% reg_pos
    rr$lit_role <- lit$role[match(rr$ref_pos, lit$position)]
    rr$domain <- as.character(cut(rr$ref_pos, c(dom_tbl$start - 0.5, max(dom_tbl$end) + 0.5),
                                  labels = make.unique(dom_tbl$name)))
    write.csv(rr, file.path(out_dir, "per_reference_residue_metrics.csv"), row.names = FALSE)
  
    cat("Conserved in both:", paste(rr$label[rr$conserved_both], collapse = " "),
        "\nPhage-specific:   ", paste(rr$label[rr$phage_specific], collapse = " "),
        "\nAbsent in phage:  ", length(which(rr$absent_in_phage)), "positions",
        "\nInsertions enriched in phage:", length(which(rr$ins_enriched == "phage")),
        "positions (plus", length(which(rr$ins_enriched == "phage (small effect)")),
        "significant but small)\n")
  
    make_figure(rr, dom_tbl, lit, reg, cfg, name, out_dir, nP, nB, k, L)
    make_cxc(rr, lit, cfg, out_dir, name)
    make_tables(rr, dom_tbl, lit, reg, cfg, out_dir, L, nP, nB)
    invisible(rr)
  }

# 3. The eight-panel figure
  cat_cols <- c("Phage-specific" = "#D7301F", "Conserved in both" = "#1B1B1B",
                "Absent in phage" = "#9E9E9E", "Other" = "#BDBDBD")
  grp_cols <- c("Phage" = "#DD1F1C", "Bacteria (random subsets, mean)" = "#005EA6")
  
  make_figure <- function(rr, dom_tbl, lit, reg, cfg, name, out_dir, nP, nB, k, L) {
    off <- cfg$offset
    xlim_ <- c(0.5, L + 0.5) + off
    brk <- pretty(c(1, L) + off, n = 10)
    xsc <- scale_x_continuous(limits = xlim_, expand = c(0, 0),
                              breaks = brk[brk >= 1 + off & brk <= L + off])
    bounds <- { b <- dom_tbl$start[-1] + off - 0.5; b[b < (L + off - 1)] }
    th <- theme_classic(base_size = 9) +
      theme(axis.title.y = element_text(size = 7.5), legend.title = element_text(size = 8),
            legend.text = element_text(size = 7))
    no_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                  axis.title.x = element_blank())
    v <- geom_vline(xintercept = bounds, colour = "grey40", linewidth = 0.25)
    lit_pos <- sort(unique(c(lit$position, reg$start, reg$end)))
    role_levels <- unique(c(lit$role, reg$role))
    role_cols <- setNames(c("#C77C00", "#1F5FA0", "#6A6A6A", "#7B3294", "#4DAF4A")[
      (seq_along(role_levels) - 1) %% 5 + 1], role_levels)
    lit_lbl <- function(y, d = rr[rr$ref_pos %in% lit_pos, ]) {
      if (nrow(d) == 0) return(NULL)
      geom_text_repel(data = d, aes(x = struct_pos, y = .data[[y]], label = label),
                      inherit.aes = FALSE, colour = "black", fontface = "bold", size = 2.1,
                      min.segment.length = 0, segment.size = 0.2, segment.colour = "black",
                      max.overlaps = Inf, box.padding = 0.3, point.padding = 0.1, seed = 1) }
    lab_top <- function(d, y, nn = n_label) { d <- d[is.finite(d[[y]]) & d[[y]] > 0, ]
      head(d[order(-d[[y]]), ], nn) }
    lab_free <- function(d, y, nn = n_label) lab_top(d[!(d$ref_pos %in% lit_pos), ], y, nn)
  
    dom_df <- transform(dom_tbl, start = start + off - 0.5, end = end + off + 0.5)
    p_dom <- ggplot() +
      geom_rect(data = dom_df, aes(xmin = start, xmax = end, ymin = -0.3, ymax = 0.3, fill = legend)) +
      scale_fill_manual(values = setNames(dom_tbl$colour[!duplicated(dom_tbl$legend)],
                                          dom_tbl$legend[!duplicated(dom_tbl$legend)]), name = "Region") +
      xsc + scale_y_continuous(limits = c(-0.35, 1.8)) + coord_cartesian(clip = "off") +
      theme_void(base_size = 9) +
      theme(legend.title = element_text(size = 8), legend.text = element_text(size = 7))
    if (nrow(reg) > 0) {
      rg <- transform(reg, start = start + off - 0.5, end = end + off + 0.5)
      rg$lane <- 0
      if (nrow(rg) > 1) for (i in 2:nrow(rg))
        rg$lane[i] <- if (rg$start[i] <= max(rg$end[1:(i - 1)])) 1 - rg$lane[i - 1] else 0
      rg$ymin <- 0.35 + 0.22 * rg$lane; rg$ymax <- rg$ymin + 0.17
      p_dom <- p_dom +
        geom_rect(data = rg, aes(xmin = start, xmax = end, ymin = ymin, ymax = ymax, colour = role),
                  fill = NA, linewidth = 0.6) +
        geom_text(data = rg, aes(x = (start + end) / 2, y = (ymin + ymax) / 2,
                                 label = paste0(role, " (", start + 0.5, "-", end - 0.5, ")")),
                  size = 1.9, colour = "black")
    }
    if (nrow(lit) > 0) {
      ld <- data.frame(x = lit$position + off, role = lit$role,
                       lab = paste0(rr$ref_aa[lit$position], lit$position + off), y = 1.0)
      run <- cumsum(c(1, diff(lit$position) != 1 | head(lit$role, -1) != tail(lit$role, -1)))
      ll <- do.call(rbind, lapply(split(ld, run), function(d)
        data.frame(x = mean(d$x), role = d$role[1],
                   lab = if (nrow(d) == 1) d$lab else paste0(d$lab[1], "-", d$lab[nrow(d)]))))
      ll$y <- 1.25 + 0.3 * (seq_len(nrow(ll)) %% 2)
      p_dom <- p_dom +
        geom_segment(data = ld, aes(x = x, xend = x, y = 0.3, yend = y, colour = role), linewidth = 0.3) +
        geom_point(data = ld, aes(x, y, colour = role), size = 1.6) +
        geom_text(data = ll, aes(x, y, label = lab), colour = "black", size = 2.1)
    }
    p_dom <- p_dom + scale_colour_manual(values = role_cols, name = "Known function\n(literature)")
  
    strip <- rbind(
      data.frame(x = rr$struct_pos, row = "Conserved in both", on = rr$conserved_both),
      data.frame(x = rr$struct_pos, row = "Phage-specific",    on = rr$phage_specific),
      data.frame(x = rr$struct_pos, row = "Absent in phage",   on = rr$absent_in_phage))
    strip$row <- factor(strip$row, levels = rev(c("Conserved in both", "Phage-specific", "Absent in phage")))
    p_strip <- ggplot(strip, aes(x, row)) + geom_tile(fill = "grey97", colour = NA) +
      geom_tile(data = strip[strip$on, ], aes(fill = row), width = 0.9, height = 0.8, show.legend = FALSE) +
      scale_fill_manual(values = c("Conserved in both" = "#1B1B1B", "Phage-specific" = "#D7301F",
                                   "Absent in phage" = "#9E9E9E")) +
      xsc + labs(y = NULL) + v + theme_minimal(base_size = 8) +
      theme(panel.grid = element_blank(), axis.text.x = element_blank(),
            axis.title.x = element_blank(), axis.text.y = element_text(size = 7))
    if (L <= 200)
      p_strip <- p_strip + geom_text(data = strip[strip$on & ave(strip$on, strip$row, FUN = sum) <= 25, ],
        aes(label = rr$ref_aa[match(x - off, rr$ref_pos)]), size = 1.8, colour = "white")
  
    rr$ratio_plot <- rr$shannon_ratio
    top_r <- suppressWarnings(max(rr$shannon_ratio[is.finite(rr$shannon_ratio)], na.rm = TRUE))
    rr$ratio_plot[is.infinite(rr$ratio_plot)] <- top_r * 1.1
    med_ratio <- median(rr$shannon_ratio[is.finite(rr$shannon_ratio)], na.rm = TRUE)
    p_ratio <- ggplot(rr, aes(struct_pos, ratio_plot)) + v +
      geom_hline(yintercept = c(1, med_ratio), linetype = c("solid", "dashed"),
                 colour = c("grey70", "grey70"), linewidth = 0.3) +
      geom_point(data = rr[!rr$low_coverage, ], aes(colour = category), size = 1.4) +
      geom_point(data = rr[rr$low_coverage, ], shape = 1, size = 1.4, colour = "grey50") +
      lit_lbl("ratio_plot") +
      geom_text_repel(data = lab_free(rr, "ratio_plot"), aes(label = label), size = 2.1,
                      min.segment.length = 0, segment.size = 0.2, max.overlaps = Inf, seed = 1) +
      scale_colour_manual(values = cat_cols, name = "Residue category", limits = names(cat_cols)) +
      xsc + labs(y = "Shannon diversity ratio\nH phage / H bacteria") + th + no_x
  
    uniq_panel <- function(y, null_col, ylab, corr_col) {
      ins_y <- paste0(y, "_ins_mean"); d <- rr
      d[[null_col]][d$low_coverage] <- NA; d[[corr_col]][d$low_coverage] <- NA
      di <- d[!is.na(d[[ins_y]]), ]
      top <- max(c(d[[y]], d[[ins_y]]), na.rm = TRUE) * 1.15
      ggplot(d, aes(struct_pos)) + v +
        (if (show_null95) geom_ribbon(aes(ymin = 0, ymax = .data[[null_col]]),
                                      fill = "grey88", alpha = 0.85) else NULL) +
        geom_line(aes(y = .data[[corr_col]]), colour = "grey70", linetype = "22", linewidth = 0.35) +
        geom_point(data = di, aes(y = .data[[ins_y]], fill = ins_median_len_phage),
                   shape = 24, size = 1.9, colour = "grey30", stroke = 0.2) +
        geom_point(data = d[!d$low_coverage, ], aes(y = .data[[y]], colour = category), size = 1.4) +
        geom_point(data = d[d$low_coverage, ], aes(y = .data[[y]]), shape = 1, size = 1.4, colour = "grey50") +
        lit_lbl(y, d[d$ref_pos %in% lit_pos, ]) +
        geom_text_repel(data = lab_free(d, y), aes(y = .data[[y]], label = label), size = 2.1,
                        min.segment.length = 0, segment.size = 0.2, max.overlaps = Inf, seed = 1) +
        scale_colour_manual(values = cat_cols, name = "Residue category", limits = names(cat_cols)) +
        scale_fill_viridis_c(option = "magma", direction = -1, trans = "log10", end = 0.9,
                             name = "Insertion length\nin phage (median aa)") +
        xsc + coord_cartesian(ylim = c(0, top)) + labs(y = ylab) + th + no_x
    }
    p_pu  <- uniq_panel("prop_unique", "prop_unique_null95",
                        "Prop. phage residues\nnot found in bacteria", "prop_unique_null_corrected")
    p_nov <- uniq_panel("novelty", "novelty_null95",
                        "1 - Jaccard containment\n(phage AA types absent in bact.)", "novelty_null_corrected")
  
    ent <- rbind(data.frame(x = rr$struct_pos, H = rr$H_phage, set = "Phage"),
                 data.frame(x = rr$struct_pos, H = rr$H_bact_sub, set = "Bacteria (random subsets, mean)"))
    p_ent <- ggplot(ent, aes(x, H, colour = set)) + v + geom_line(linewidth = 0.35) +
      geom_point(size = 0.6) + lit_lbl("H_phage") +
      scale_colour_manual(values = grp_cols, name = "Group") + xsc +
      labs(y = "Shannon entropy\n(bits)") + th + no_x
  
    occ <- rbind(data.frame(x = rr$struct_pos, o = rr$occ_phage, set = "Phage"),
                 data.frame(x = rr$struct_pos, o = rr$occ_bact,  set = "Bacteria"))
    p_occ <- ggplot(occ, aes(x, o, colour = set)) + v +
      annotate("rect", xmin = xlim_[1], xmax = xlim_[2], ymin = 0, ymax = del_occ, fill = "grey92") +
      geom_line(linewidth = 0.35, show.legend = FALSE) +
      geom_point(data = rr[rr$absent_in_phage, ], aes(struct_pos, occ_phage), inherit.aes = FALSE,
                 shape = 4, size = 2, colour = "#D7301F", stroke = 0.7) +
      lit_lbl("occ_phage") +
      scale_colour_manual(values = c(grp_cols, "Bacteria" = "#005EA6"), guide = "none") +
      scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + xsc +
      labs(y = "Fraction of seqs\nwith a residue") + th + no_x
    if (any(rr$absent_in_phage)) {          # label runs, not every residue
      ap <- rr$ref_pos[rr$absent_in_phage]; run <- cumsum(c(1, diff(ap) != 1))
      runs <- do.call(rbind, lapply(split(ap, run), function(vv)
        data.frame(ref_pos = vv[1], len = length(vv),
                   lab = if (length(vv) == 1) rr$label[vv[1]]
                         else paste0(rr$label[vv[1]], "-", rr$label[vv[length(vv)]]))))
      runs <- head(runs[order(-runs$len), ], 8)
      runs$struct_pos <- runs$ref_pos + off; runs$occ_phage <- rr$occ_phage[runs$ref_pos]
      p_occ <- p_occ + geom_text_repel(data = runs, aes(struct_pos, occ_phage, label = lab),
        inherit.aes = FALSE, size = 2.1, nudge_y = 0.3, segment.size = 0.2, seed = 1, max.overlaps = Inf)
    }
  
    insd <- rbind(data.frame(x = rr$struct_pos, frac = rr$ins_frac_phage, len = rr$ins_median_len_phage),
                  data.frame(x = rr$struct_pos, frac = -rr$ins_frac_bact, len = rr$ins_median_len_bact))
    insd <- insd[!is.na(insd$frac) & insd$frac != 0, ]
    p_ins <- ggplot(insd, aes(x, frac, fill = len)) + v +
      geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.3) + geom_col(width = 0.85) +
      annotate("text", x = xlim_[1] + 2, y = c(0.9, -0.9), label = c("phage", "bacteria"),
               hjust = 0, size = 2.5, fontface = "italic") +
      scale_fill_viridis_c(option = "magma", direction = -1, trans = "log10", end = 0.9, guide = "none") +
      scale_y_continuous(limits = c(-1.05, 1), breaks = c(-1, -0.5, 0, 0.5, 1),
                         labels = c("1", "0.5", "0", "0.5", "1")) +
      xsc + labs(y = "Fraction of seqs with an\ninsertion before residue",
                 x = paste("Residue,", cfg$label)) + th
  
    fig <- p_dom / p_strip / p_ratio / p_pu / p_nov / p_ent / p_occ / p_ins +
      plot_layout(heights = c(0.55, 0.45, 1.1, 1, 1, 0.75, 0.55, 1), guides = "collect") +
      plot_annotation(
        title = paste0(cfg$label, ": diversity of phage sequences relative to bacterial homologues"),
        subtitle = sprintf(paste0(
          "%d phage vs %d bacterial sequences. Filled circles: reference positions (hollow: < %d%% of phage have a residue); ",
          "residues of known function are named in black in every panel.\n",
          "Shannon ratio: bacterial entropy averaged over %d random subsets of %d bacteria (lines: ratio = 1 and median = %.2f). ",
          "Dashed line: chance level corrected for the %d positions tested.\n",
          "Triangles: mean over alignment columns inserted before the residue, coloured by median insertion length in phage."),
          nP, nB, round(100 * del_occ), n_rep, k, med_ratio, L),
        theme = theme(plot.subtitle = element_text(size = 6.5), plot.title = element_text(size = 11)))
    w <- max(10, min(24, 10 + (L - 120) / 60))
    ggsave(file.path(out_dir, paste0(name, "_site_diversity.pdf")), fig, width = w, height = 13,
           device = grDevices::cairo_pdf)
    ggsave(file.path(out_dir, paste0(name, "_site_diversity.png")), fig, width = w, height = 13, dpi = 300)
  }

# 4. ChimeraX scripts: black background, and a white-background variant
  as_ranges <- function(p) { p <- sort(p); g <- cumsum(c(1, diff(p) != 1))
    paste(vapply(split(p, g), function(v) if (length(v) == 1) as.character(v)
                 else paste0(min(v), "-", max(v)), ""), collapse = ",") }
  ramp <- function(v, stops) { if (is.na(v)) return(NA_character_)
    br <- as.numeric(names(stops)); v <- max(min(v, max(br)), min(br))
    i <- max(which(br <= v)); if (i == length(br)) return(stops[[i]])
    t <- (v - br[i]) / (br[i + 1] - br[i])
    m <- (1 - t) * col2rgb(stops[[i]]) + t * col2rgb(stops[[i + 1]])
    rgb(m[1], m[2], m[3], maxColorValue = 255) }
  
  make_cxc <- function(rr, lit, cfg, out_dir, name) {
    if (is.na(cfg$structure) || !file.exists(cfg$structure)) {
      cat("No structure for", name, "- skipping the ChimeraX scripts\n"); return(invisible(NULL)) }
    spec <- paste0("/", cfg$chains)
    block <- function(values, stops, novalue) {
      cols <- vapply(values, ramp, "", stops = stops); cols[is.na(cols)] <- novalue
      byc <- tapply(rr$struct_pos, toupper(cols), as_ranges)
      paste0("color ", spec, ":", byc, " ", names(byc)) }
    sticks <- function(pos, col) if (length(pos) == 0) character(0) else c(
      paste0("show ", spec, ":", as_ranges(pos), " atoms"),
      paste0("style ", spec, ":", as_ranges(pos), " stick"),
      paste0("label ", spec, ":", as_ranges(pos),
             " residues text \"{0.name}{0.number}\" height 2 color ", col))
    writer <- function(file, values, stops, title, bg, novalue, labcol, extra = character(0)) {
      writeLines(c(paste("#", title),
        "# Every residue is coloured explicitly: no .defattr attributes are needed.",
        paste0("# Values describe chain(s) ", cfg$chains,
               if (!is.na(cfg$other)) paste0("; chain(s) ", cfg$other, " are neutral grey.") else "."),
        paste0("open \"", cfg$structure, "\""),
        "hide atoms", "show cartoons",
        paste("set bgColor", bg), "lighting soft", "lighting shadows false",
        "graphics silhouettes true width 1.5",
        paste("color", if (bg == "white") "#FFFFFF" else "#808080"), "",
        block(values, stops, novalue), "",
        if (!is.na(cfg$other)) paste0("color /", cfg$other, " ",
                                      if (bg == "white") "#8C8C8C" else "#5A5A5A") else NULL, "",
        paste0("key ", paste(paste0(unlist(stops), ":", names(stops)), collapse = " "),
               " pos 0.33,0.07 size 0.34,0.025 labelColor ", labcol, " fontSize 14"),
        paste0("2dlabels text \"", title, "\" xpos 0.33 ypos 0.11 size 15 color ", labcol), "",
        extra, "", "view"), file) }
  
    dark_ratio  <- c("0" = "#005EA6", "1" = "#FFFFFF", "4" = "#DD1F1C")
    white_ratio <- c("0" = "#4575B4", "1" = "#FFFFBF", "2.5" = "#FDAE61", "4" = "#D73027")
    uniq_stops  <- c("0" = "#FFF7EC", "0.03" = "#FDBB84", "0.07" = "#EF6548", "0.12" = "#B30000")
    ins_stops   <- c("0" = "#FFFFFF", "0.25" = "#9E9AC8", "0.5" = "#54278F", "0.9" = "#2A1250")
  
    writer(file.path(out_dir, "chimerax_shannon_ratio.cxc"), rr$shannon_ratio, dark_ratio,
           "Shannon diversity ratio (phage / bacteria)", "black", "#808080", "white",
           sticks(lit$position, "white"))
    writer(file.path(out_dir, "chimerax_white_shannon_ratio.cxc"), rr$shannon_ratio, white_ratio,
           "Shannon diversity ratio (phage / bacteria)", "white", "#B0B0B0", "black",
           sticks(lit$position, "black"))
    writer(file.path(out_dir, "chimerax_prop_unique.cxc"), rr$prop_unique, uniq_stops,
           "Prop. phage residues not found in bacteria", "black", "#808080", "white",
           sticks(lit$position, "white"))
    writer(file.path(out_dir, "chimerax_phage_specific.cxc"), rr$prop_unique_sig, uniq_stops,
           "Phage-specific residues (significant only)", "black", "#808080", "white",
           c(sticks(rr$struct_pos[rr$phage_specific], "red"),
             "# grey = no significant excess of phage-only amino acids"))
    writer(file.path(out_dir, "chimerax_insertion_enrichment.cxc"), rr$ins_frac_phage_sig, ins_stops,
           "Fraction of phage with an insertion before this residue (significant only)",
           "black", "#808080", "white",
           c(sticks(rr$struct_pos[rr$ins_enriched == "phage" & rr$ins_frac_phage >= 0.25], "white"),
             "# grey = insertion not significantly more frequent in phage"))
  }
  
  ## ---------------------------------------------------------------------------
  ## 5. Annotation tables
  ## ---------------------------------------------------------------------------
  make_tables <- function(rr, dom_tbl, lit, reg, cfg, out_dir, L, nP, nB) {
    grab <- function(d, col) if (!is.null(d[[col]])) as.character(d[[col]]) else rep("", nrow(d))
    src <- rbind(
      data.frame(feature = "Region", residues = paste0(dom_tbl$start, "-", dom_tbl$end),
                 role = dom_tbl$name, evidence = grab(dom_tbl, "evidence"),
                 reference = grab(dom_tbl, "reference"), stringsAsFactors = FALSE),
      if (nrow(reg) > 0) data.frame(feature = "Conserved site",
                 residues = paste0(reg$start, "-", reg$end), role = reg$role,
                 evidence = grab(reg, "evidence"), reference = grab(reg, "reference"),
                 stringsAsFactors = FALSE),
      if (nrow(lit) > 0) data.frame(feature = "Residue",
                 residues = paste0(rr$ref_aa[lit$position], lit$position), role = lit$role,
                 evidence = grab(lit, "evidence"), reference = grab(lit, "reference"),
                 stringsAsFactors = FALSE))
    write.csv(src, file.path(out_dir, "annotation_sources.csv"), row.names = FALSE)
    md <- function(d, head) c(paste0("| ", paste(head, collapse = " | "), " |"),
      paste0("|", paste(rep("---", length(head)), collapse = "|"), "|"),
      apply(d, 1, function(r) paste0("| ", paste(gsub("\\|", "/", as.character(r)), collapse = " | "), " |")))
    writeLines(c(paste("#", cfg$label, "- annotations used in the site-diversity analysis"), "",
      paste0("Reference: **", cfg$reference, "** (", L, " residues); ", nP, " phage and ",
             nB, " bacterial sequences. Numbering is that of this sequence."),
      paste0("Generated by `site_diversity_all_NAPs.R` on ", format(Sys.Date()), "."), "",
      md(src[, c("residues", "role", "evidence", "reference")],
         c("Residues", "Role", "Evidence", "Source")), "",
      "## Settings", "",
      paste0("- permutations: ", n_rep, "; significance: BH q < ", sig_q),
      paste0("- conserved in both: dominant amino acid in >= ", 100 * cons_freq, "% of both groups"),
      paste0("- phage-specific: BH q < ", sig_q, " and carried by >= ", min_phage_seqs, " phage sequences"),
      paste0("- absent in phage: residue in < ", 100 * del_occ, "% of phage"),
      paste0("- insertion enrichment: BH q < ", sig_q, ", difference >= ", 100 * min_ins_diff,
             " points and ratio >= ", min_ins_ratio)),
      file.path(out_dir, "annotation_sources.md"))
  }
  
  ## ---------------------------------------------------------------------------
  ## 6. Run the three families, then the combined A4 page
  ## ---------------------------------------------------------------------------
  dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
  all_rr <- list()
  for (nm in names(families)) all_rr[[nm]] <- run_family(nm, families[[nm]])
  
  combined_A4 <- function() {
    ratio_max <- 5; ins_len_range <- c(1, 30); base_size <- 6
    th <- theme_classic(base_size = base_size) +
      theme(axis.title.y = element_text(size = base_size - 0.5, lineheight = 0.9),
            axis.title.x = element_text(size = base_size),
            axis.text = element_text(size = base_size - 1),
            plot.margin = margin(1, 2, 1, 2), legend.key.size = unit(0.26, "cm"),
            legend.title = element_text(size = base_size),
            legend.text = element_text(size = base_size - 1))
    no_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                  axis.title.x = element_blank(), axis.line.x = element_blank())
    block <- function(nm) {
      rr <- all_rr[[nm]]; cfg <- families[[nm]]
      dom <- read_tsv_opt(cfg$domains); lit <- read_tsv_opt(cfg$residues)
      L <- max(rr$ref_pos)
      xsc <- scale_x_continuous(limits = c(0.5, L + 0.5), expand = c(0, 0),
                                breaks = scales::breaks_pretty(6))
      bounds <- if (!is.null(dom)) { b <- dom$start[-1] - 0.5; b[b < L - 1] } else numeric(0)
      v <- geom_vline(xintercept = bounds, colour = "grey45", linewidth = 0.2)
      p_bar <- ggplot() + xsc + scale_y_continuous(limits = c(-0.6, 1.25), expand = c(0, 0)) +
        theme_void(base_size = base_size)
      if (!is.null(dom)) {
        if (is.null(dom$colour)) dom$colour <- "#BDBDBD"
        p_bar <- p_bar + geom_rect(data = dom, aes(xmin = start - 0.5, xmax = end + 0.5,
                                                   ymin = -0.45, ymax = 0.45, fill = name),
                                   show.legend = FALSE) +
          scale_fill_manual(values = setNames(dom$colour, dom$name))
        wide <- dom[(dom$end - dom$start) / L > 0.12, ]
        if (nrow(wide) > 0) p_bar <- p_bar +
          geom_text(data = wide, aes(x = (start + end) / 2, y = 0, label = sub(" *\\(.*", "", name)),
                    size = 1.55, colour = "white", fontface = "bold")
      }
      if (!is.null(lit)) p_bar <- p_bar +
        geom_segment(data = lit, aes(x = position, xend = position, y = 0.5, yend = 0.95),
                     colour = "black", linewidth = 0.2) +
        geom_point(data = lit, aes(position, 0.95), colour = "black", size = 0.35)
      p_bar <- p_bar + annotate("text", x = 0.5, y = 1.15, hjust = 0, vjust = 1,
                                label = paste0(nm, " - ", cfg$label), size = 2.4, fontface = "bold")
  
      rr$ratio_plot <- pmin(rr$shannon_ratio, ratio_max)
      rr$ratio_plot[is.infinite(rr$shannon_ratio)] <- ratio_max
      rr$clipped <- !is.na(rr$shannon_ratio) & rr$shannon_ratio > ratio_max
      lab <- rr[!rr$low_coverage & is.finite(rr$shannon_ratio), ]
      lab <- head(lab[order(-lab$shannon_ratio), ], 3)
      p1 <- ggplot(rr, aes(ref_pos, ratio_plot)) + v +
        geom_hline(yintercept = 1, colour = "grey70", linewidth = 0.25) +
        geom_point(data = rr[!rr$low_coverage, ], aes(colour = category), size = 0.55) +
        geom_point(data = rr[rr$low_coverage, ], shape = 1, size = 0.55, colour = "grey55", stroke = 0.2) +
        geom_point(data = rr[rr$clipped, ], shape = 2, size = 0.7, colour = "grey30", stroke = 0.25) +
        geom_text_repel(data = lab, aes(label = label), size = 1.7, colour = "black",
                        segment.size = 0.15, min.segment.length = 0, max.overlaps = Inf, seed = 1) +
        scale_colour_manual(values = cat_cols, name = "Residue", limits = names(cat_cols)) +
        xsc + coord_cartesian(ylim = c(0, ratio_max)) + labs(y = "H phage /\nH bacteria") + th + no_x
      d <- rr; d$novelty_null_corrected[d$low_coverage] <- NA
      di <- d[!is.na(d$novelty_ins_mean), ]
      top <- max(c(d$novelty, d$novelty_ins_mean), na.rm = TRUE) * 1.12
      p2 <- ggplot(d, aes(ref_pos)) + v +
        geom_line(aes(y = novelty_null_corrected), colour = "grey70", linetype = "22", linewidth = 0.25) +
        geom_point(data = di, aes(y = novelty_ins_mean, fill = ins_median_len_phage),
                   shape = 24, size = 0.8, colour = "grey30", stroke = 0.12) +
        geom_point(data = d[!d$low_coverage, ], aes(y = novelty, colour = category), size = 0.55) +
        geom_point(data = d[d$low_coverage, ], aes(y = novelty), shape = 1, size = 0.55,
                   colour = "grey55", stroke = 0.2) +
        scale_colour_manual(values = cat_cols, name = "Residue", limits = names(cat_cols)) +
        scale_fill_viridis_c(option = "magma", direction = -1, trans = "log10", end = 0.9,
                             limits = ins_len_range, oob = scales::squish,
                             name = "Insertion length (aa)") +
        xsc + coord_cartesian(ylim = c(0, top)) + labs(y = "1 - Jaccard\ncontainment") + th + no_x
      occ <- rbind(data.frame(x = rr$ref_pos, o = rr$occ_phage, set = "Phage"),
                   data.frame(x = rr$ref_pos, o = rr$occ_bact,  set = "Bacteria"))
      p3 <- ggplot(occ, aes(x, o, colour = set)) + v + geom_line(linewidth = 0.3) +
        scale_colour_manual(values = c("Phage" = "#DD1F1C", "Bacteria" = "#005EA6"), name = "Sequences") +
        scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + xsc +
        labs(y = "Fraction with\na residue") + th + no_x
      ins <- rbind(data.frame(x = rr$ref_pos, f = rr$ins_frac_phage, len = rr$ins_median_len_phage),
                   data.frame(x = rr$ref_pos, f = -rr$ins_frac_bact, len = rr$ins_median_len_bact))
      ins <- ins[!is.na(ins$f) & ins$f != 0, ]
      p4 <- ggplot(ins, aes(x, f, fill = len)) + v +
        geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.2) + geom_col(width = 0.9) +
        scale_fill_viridis_c(option = "magma", direction = -1, trans = "log10", end = 0.9,
                             limits = ins_len_range, oob = scales::squish, name = "Insertion length (aa)") +
        scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1), labels = c("1", "0", "1")) +
        xsc + labs(y = "Insertions\nph. / bact.", x = paste0("Residue (", nm, ")")) + th
      p_bar / p1 / p2 / p3 / p4 + plot_layout(heights = c(0.32, 1, 1, 0.75, 0.9))
    }
    fig <- wrap_plots(lapply(names(families), block), ncol = 1) +
      plot_layout(guides = "collect") &
      theme(legend.position = "bottom", legend.box = "horizontal",
            legend.box.just = "center", legend.spacing.x = unit(0.5, "cm"),
            legend.margin = margin(0, 2, 0, 2), legend.justification = "center") &
      guides(colour = guide_legend(order = 1, nrow = 2, byrow = TRUE,
                                   override.aes = list(size = 1.1)),
             fill = guide_colourbar(order = 2, barwidth = unit(2.4, "cm"),
                                    barheight = unit(0.22, "cm"), title.vjust = 1))
    ggsave(file.path(out_root, "site_diversity_three_families_A4.pdf"), fig,
           width = 8.27, height = 11.69, units = "in", device = grDevices::cairo_pdf)
    ggsave(file.path(out_root, "site_diversity_three_families_A4.png"), fig,
           width = 8.27, height = 11.69, units = "in", dpi = 400)
  }
  combined_A4()
  
  cat("\nFinished. Results in", out_root, "\n")
  print(sessionInfo()$otherPkgs[c("ggplot2", "patchwork", "ggrepel")] |>
          vapply(function(p) as.character(p$Version), ""))
