# Technical replicate comparisons and reference deviation
# Run from the repository root with Rscript run.R 11.

# ------------------------------ CONFIG ----------------------------------------
FILES <- list(
  rna_rna = prior("04", "concordance_repeated_df.txt"),
  rna_dna = prior("04", "concordance_compared_df.txt"),
  allele  = prior("04", "allele_sequence.concordance.txt")
)

OUTDIR <- "A02_results"

# against accidentally pointing this script at a different concordance dataset.
EXPECTED_TECHNICAL_PAIRS <- 25L
EXPECTED_RNADNA_SAMPLE_PAIRS <- 65L

# ------------------------------ PACKAGES --------------------------------------
if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("Package 'data.table' is required. Install it with install.packages('data.table').", call. = FALSE)
}
suppressPackageStartupMessages({
  library(data.table)
})

# ------------------------------ UTILITIES -------------------------------------
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

STATUS_FILE <- file.path(OUTDIR, "A02_RUN_STATUS.txt")
LOG_FILE <- file.path(OUTDIR, "A02_run.log")
if (file.exists(STATUS_FILE)) file.remove(STATUS_FILE)
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)

logmsg <- function(...) {
  z <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste(..., collapse = ""))
  cat(z, "\n")
  cat(z, "\n", file = LOG_FILE, append = TRUE)
}

fail <- function(...) stop(paste(..., collapse = ""), call. = FALSE)

need_file <- function(path) {
  if (!file.exists(path)) fail("Required input missing: ", path)
  invisible(TRUE)
}

need_cols <- function(d, cols, label) {
  miss <- setdiff(cols, names(d))
  if (length(miss)) fail(label, " is missing required column(s): ", paste(miss, collapse = ", "))
  invisible(TRUE)
}

write_tsv <- function(x, name) {
  data.table::fwrite(x, file.path(OUTDIR, name), sep = "\t", quote = FALSE, na = "NA")
}

fmt_pct <- function(x, digits = 2) {
  if (!length(x) || is.na(x)) return("NA")
  paste0(formatC(x, digits = digits, format = "f"), "%")
}

fmt_num <- function(x, digits = 3) {
  if (!length(x) || is.na(x)) return("NA")
  formatC(x, digits = digits, format = "f")
}

p_display <- function(p) {
  if (length(p) == 0 || is.na(p)) return("NA")
  if (p == 0 || p < 2.2e-16) return("<2.2e-16")
  format(p, scientific = TRUE, digits = 3)
}

parse_gt2 <- function(x) {
  # The files use two integer indices. Parse only unique strings to avoid
  # millions of repeated regex and trim operations on the same diplotypes.
  uniq <- unique(as.character(x))
  parsed <- t(vapply(uniq, function(g) {
    miss <- c(NA_character_, NA_character_)
    if (is.na(g)) return(miss)
    alleles <- trimws(strsplit(trimws(g), "[,|/]")[[1]])
    if (length(alleles)!=2L || any(!grepl("^[0-9]+$", alleles))) return(miss)
    alleles
  }, FUN.VALUE=character(2), USE.NAMES=FALSE))
  colnames(parsed) <- c("a1", "a2")
  parsed[match(x, uniq),,drop=FALSE]
}

copy_bin <- function(x) {
  y <- round(abs(x))
  cut(
    y,
    breaks = c(-Inf, 0.5, 1.5, 2.5, 3.5, 4.5, Inf),
    labels = c("0", "1", "2", "3", "4", ">=5"),
    right = TRUE
  )
}

depth_bin <- function(x) {
  cut(
    x,
    breaks = c(-Inf, 10, 20, 30, Inf),
    labels = c("<10", "10-19", "20-29", ">=30"),
    right = FALSE
  )
}

conc_label <- function(x) {
  factor(
    x,
    levels = c(2, 1, 0),
    labels = c("identical", "partial_identical", "non_identical")
  )
}

allele_share_score <- function(x) {
  ifelse(x == 2, 1, ifelse(x == 1, 0.5, ifelse(x == 0, 0, NA_real_)))
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  median(x)
}

# Return the non-shared allele index from each diploid genotype for a
nonshared_indices <- function(g1, g2) {
  a <- strsplit(as.character(g1), ",", fixed = TRUE)[[1]]
  b <- strsplit(as.character(g2), ",", fixed = TRUE)[[1]]
  if (length(a) != 2L || length(b) != 2L) return(c(NA_character_, NA_character_))

  for (i in seq_along(a)) {
    for (j in seq_along(b)) {
      if (!is.na(a[i]) && !is.na(b[j]) && a[i] == b[j]) {
        return(c(a[-i][1], b[-j][1]))
      }
    }
  }
  c(NA_character_, NA_character_)
}

qc_rows <- list()
add_qc <- function(check, observed, expected = NA, pass = TRUE, note = "", critical = TRUE) {
  pass_ok <- isTRUE(pass)
  status <- if (pass_ok) "PASS" else "FAIL"
  qc_rows[[length(qc_rows) + 1L]] <<- data.frame(
    check = check,
    observed = as.character(observed),
    expected = as.character(expected),
    status = status,
    note = note,
    stringsAsFactors = FALSE
  )
  logmsg("QC [", status, "] ", check, "; observed=", observed, "; expected=", expected)
  if (!pass_ok && critical) {
    fail("QC failed: ", check, "; observed=", observed, "; expected=", expected, ". ", note)
  }
  invisible(pass_ok)
}

core_rows <- list()
add_core <- function(section, metric, value, note = "") {
  core_rows[[length(core_rows) + 1L]] <<- data.frame(
    section = section,
    metric = metric,
    value = as.character(value),
    note = note,
    stringsAsFactors = FALSE
  )
}

# ------------------------------ MAIN ------------------------------------------
main <- function() {
  cat("A02 RNA-RNA reproducibility analysis v1.2 started\n", file = STATUS_FILE)
  logmsg("11_replicates started")

  invisible(lapply(FILES, need_file))

  logmsg("Phase 1/6: reading source tables")
  # Force genotype fields to CHARACTER.
  # On some Windows/data.table configurations, values such as "6,7" can be
  # auto-interpreted as decimal numbers (6.7), which destroys the two allele
  # indices and causes 0% copy-number mapping.
  rr <- fread(
    FILES$rna_rna, sep = "\t", header = TRUE, data.table = TRUE,
    na.strings = c("NA", "NaN", "."),
    colClasses = list(
      character = c("individual","duplication1","duplication2","locus","GT1","GT2")
    )
  )
  rd <- fread(
    FILES$rna_dna, sep = "\t", header = TRUE, data.table = TRUE,
    na.strings = c("NA", "NaN", "."),
    colClasses = list(
      character = c("individual","RNA","DNA","locus","GT_RNA","GT_DNA")
    )
  )
  al <- fread(
    FILES$allele, sep = "\t", header = TRUE, data.table = TRUE,
    na.strings = c("NA", "NaN", "."),
    colClasses = list(
      character = c("locus","allele_group","sequence","ncopy_label")
    )
  )

  need_cols(rr, c("individual","duplication1","duplication2","locus","GT1","GT2","concordance","DP1","DP2"),
            prior("04", "concordance_repeated_df.txt"))
  need_cols(rd, c("individual","RNA","DNA","locus","GT_RNA","GT_DNA","concordance","DP_RNA","DP_DNA"),
            prior("04", "concordance_compared_df.txt"))
  need_cols(al, c("locus","allele_group","ncopy"), prior("04", "allele_sequence.concordance.txt"))

  logmsg("GT parsing diagnostics: rr$GT1 class=", class(rr$GT1)[1],
         "; examples=", paste(head(na.omit(unique(rr$GT1)), 5), collapse = ", "))
  logmsg("GT parsing diagnostics: rd$GT_RNA class=", class(rd$GT_RNA)[1],
         "; examples=", paste(head(na.omit(unique(rd$GT_RNA)), 5), collapse = ", "))

  rr_gt_preview <- parse_gt2(head(na.omit(rr$GT1), min(100L, sum(!is.na(rr$GT1)))))
  rd_gt_preview <- parse_gt2(head(na.omit(rd$GT_RNA), min(100L, sum(!is.na(rd$GT_RNA)))))
  add_qc(
    "RNA-RNA GT fields parsed as two allele indices",
    sum(complete.cases(rr_gt_preview)),
    nrow(rr_gt_preview),
    nrow(rr_gt_preview) > 0L && all(complete.cases(rr_gt_preview)),
    note = "GT columns must remain character strings such as 6,7; v1.1 forces character import."
  )
  add_qc(
    "RNA-DNA GT fields parsed as two allele indices",
    sum(complete.cases(rd_gt_preview)),
    nrow(rd_gt_preview),
    nrow(rd_gt_preview) > 0L && all(complete.cases(rd_gt_preview)),
    note = "GT columns must remain character strings such as 0,1; v1.1 forces character import."
  )

  rr[, `:=`(
    concordance = as.integer(concordance),
    DP1 = as.numeric(DP1),
    DP2 = as.numeric(DP2)
  )]
  rd[, `:=`(
    concordance = as.integer(concordance),
    DP_RNA = as.numeric(DP_RNA),
    DP_DNA = as.numeric(DP_DNA)
  )]
  al[, `:=`(
    locus = as.character(locus),
    allele_group = as.character(allele_group),
    ncopy = as.numeric(ncopy)
  )]

  add_qc(
    "RNA-RNA concordance codes",
    paste(sort(unique(rr$concordance)), collapse = ","),
    "0,1,2",
    setequal(na.omit(unique(rr$concordance)), c(0L,1L,2L))
  )
  add_qc(
    "RNA-DNA concordance codes",
    paste(sort(unique(rd$concordance)), collapse = ","),
    "0,1,2",
    setequal(na.omit(unique(rd$concordance)), c(0L,1L,2L))
  )
  add_qc(
    "technical replicate pairs",
    uniqueN(rr$individual),
    EXPECTED_TECHNICAL_PAIRS,
    uniqueN(rr$individual) == EXPECTED_TECHNICAL_PAIRS
  )
  add_qc(
    "RNA-DNA sample pairs",
    uniqueN(rd$RNA),
    EXPECTED_RNADNA_SAMPLE_PAIRS,
    uniqueN(rd$RNA) == EXPECTED_RNADNA_SAMPLE_PAIRS
  )

  logmsg("Phase 2/6: mapping allele indices to repeat copy numbers")

  rr_locus_overlap <- length(intersect(unique(rr$locus), unique(al$locus)))
  rd_locus_overlap <- length(intersect(unique(rd$locus), unique(al$locus)))
  add_qc(
    "RNA-RNA loci represented in allele table",
    paste0(rr_locus_overlap, "/", uniqueN(rr$locus)),
    "all RNA-RNA loci",
    rr_locus_overlap == uniqueN(rr$locus)
  )
  add_qc(
    "RNA-DNA loci represented in allele table",
    paste0(rd_locus_overlap, "/", uniqueN(rd$locus)),
    "all RNA-DNA loci",
    rd_locus_overlap == uniqueN(rd$locus)
  )

  al_key <- paste(al$locus, al$allele_group, sep = "@")
  if (anyDuplicated(al_key)) fail("allele_sequence.concordance.txt has duplicated locus@allele_group keys.")
  ncopy_lu <- setNames(al$ncopy, al_key)

  ref_rows <- al[allele_group == "0"]
  if (anyDuplicated(ref_rows$locus)) fail("More than one reference allele row was found for at least one locus.")
  ref_lu <- setNames(ref_rows$ncopy, ref_rows$locus)

  # RNA-RNA mapping
  rr_g1 <- parse_gt2(rr$GT1)
  rr_g2 <- parse_gt2(rr$GT2)
  rr[, `:=`(
    r1_i1 = rr_g1[,1], r1_i2 = rr_g1[,2],
    r2_i1 = rr_g2[,1], r2_i2 = rr_g2[,2]
  )]
  rr[, `:=`(
    ref_c = unname(ref_lu[locus]),
    c_r1a = unname(ncopy_lu[paste(locus, r1_i1, sep = "@")]),
    c_r1b = unname(ncopy_lu[paste(locus, r1_i2, sep = "@")]),
    c_r2a = unname(ncopy_lu[paste(locus, r2_i1, sep = "@")]),
    c_r2b = unname(ncopy_lu[paste(locus, r2_i2, sep = "@")])
  )]
  rr[, mapping_ok := complete.cases(ref_c, c_r1a, c_r1b, c_r2a, c_r2b)]
  rr_map_rate <- mean(rr$mapping_ok)
  add_qc(
    "RNA-RNA allele-index to copy-number mapping",
    sprintf("%.4f%%", 100 * rr_map_rate),
    ">=99%",
    is.finite(rr_map_rate) && rr_map_rate >= 0.99
  )

  rr_m <- rr[mapping_ok == TRUE]
  rr_m[, ref_dev := pmax(
    abs(c_r1a - ref_c), abs(c_r1b - ref_c),
    abs(c_r2a - ref_c), abs(c_r2b - ref_c)
  )]
  rr_m[, ref_dev_bin := copy_bin(ref_dev)]
  rr_m[, min_DP := pmin(DP1, DP2)]
  rr_m[, DP_bin := depth_bin(min_DP)]
  rr_m[, conc_label := conc_label(concordance)]
  rr_m[, allele_share := allele_share_score(concordance)]

  # definition and is based on the DNA genotype.
  rd_gr <- parse_gt2(rd$GT_RNA)
  rd_gd <- parse_gt2(rd$GT_DNA)
  rd[, `:=`(
    rna_i1 = rd_gr[,1], rna_i2 = rd_gr[,2],
    dna_i1 = rd_gd[,1], dna_i2 = rd_gd[,2]
  )]
  rd[, `:=`(
    ref_c = unname(ref_lu[locus]),
    rna_c1 = unname(ncopy_lu[paste(locus, rna_i1, sep = "@")]),
    rna_c2 = unname(ncopy_lu[paste(locus, rna_i2, sep = "@")]),
    dna_c1 = unname(ncopy_lu[paste(locus, dna_i1, sep = "@")]),
    dna_c2 = unname(ncopy_lu[paste(locus, dna_i2, sep = "@")])
  )]
  rd[, mapping_ok := complete.cases(ref_c, rna_c1, rna_c2, dna_c1, dna_c2)]
  rd_map_rate <- mean(rd$mapping_ok)
  add_qc(
    "RNA-DNA allele-index to copy-number mapping",
    sprintf("%.4f%%", 100 * rd_map_rate),
    ">=99%",
    is.finite(rd_map_rate) && rd_map_rate >= 0.99
  )

  rd_m <- rd[mapping_ok == TRUE]
  rd_m[, ref_dev := pmax(abs(dna_c1 - ref_c), abs(dna_c2 - ref_c))]
  rd_m[, ref_dev_bin := copy_bin(ref_dev)]
  rd_m[, DP_bin := depth_bin(DP_RNA)]
  rd_m[, conc_label := conc_label(concordance)]
  rd_m[, allele_share := allele_share_score(concordance)]

  logmsg("Phase 3/6: summarizing concordance")

  # Overall call-weighted concordance
  overall_rr <- rr[, .(
    n_calls = .N,
    identical_pct = 100 * mean(concordance == 2, na.rm = TRUE),
    partial_identical_pct = 100 * mean(concordance == 1, na.rm = TRUE),
    non_identical_pct = 100 * mean(concordance == 0, na.rm = TRUE),
    mean_allele_sharing_pct = 100 * mean(allele_share_score(concordance), na.rm = TRUE)
  )]
  overall_rr[, comparison := "RNA-RNA_call_weighted"]

  overall_rd <- rd[, .(
    n_calls = .N,
    identical_pct = 100 * mean(concordance == 2, na.rm = TRUE),
    partial_identical_pct = 100 * mean(concordance == 1, na.rm = TRUE),
    non_identical_pct = 100 * mean(concordance == 0, na.rm = TRUE),
    mean_allele_sharing_pct = 100 * mean(allele_share_score(concordance), na.rm = TRUE)
  )]
  overall_rd[, comparison := "RNA-DNA_call_weighted"]

  rr_pair <- rr[, .(
    n_calls = .N,
    identical = mean(concordance == 2, na.rm = TRUE),
    partial = mean(concordance == 1, na.rm = TRUE),
    non_identical = mean(concordance == 0, na.rm = TRUE)
  ), by = individual]

  rd_pair <- rd[, .(
    n_calls = .N,
    identical = mean(concordance == 2, na.rm = TRUE),
    partial = mean(concordance == 1, na.rm = TRUE),
    non_identical = mean(concordance == 0, na.rm = TRUE)
  ), by = RNA]

  overall_rr_pair <- data.table(
    comparison = "RNA-RNA_mean_of_pairs",
    n_calls = sum(rr_pair$n_calls),
    identical_pct = 100 * mean(rr_pair$identical),
    partial_identical_pct = 100 * mean(rr_pair$partial),
    non_identical_pct = 100 * mean(rr_pair$non_identical),
    mean_allele_sharing_pct = 100 * mean(rr_pair$identical + 0.5 * rr_pair$partial)
  )
  overall_rd_pair <- data.table(
    comparison = "RNA-DNA_mean_of_sample_pairs",
    n_calls = sum(rd_pair$n_calls),
    identical_pct = 100 * mean(rd_pair$identical),
    partial_identical_pct = 100 * mean(rd_pair$partial),
    non_identical_pct = 100 * mean(rd_pair$non_identical),
    mean_allele_sharing_pct = 100 * mean(rd_pair$identical + 0.5 * rd_pair$partial)
  )

  overall_out <- rbindlist(list(overall_rr, overall_rr_pair, overall_rd, overall_rd_pair), fill = TRUE)
  setcolorder(overall_out, c("comparison","n_calls","identical_pct","partial_identical_pct",
                            "non_identical_pct","mean_allele_sharing_pct"))
  write_tsv(overall_out, "A02_01_overall_concordance.tsv")

  # Reference-deviation summaries
  conc_by_dev <- function(d, comparison_label) {
    ans <- d[, .(
      n_calls = .N,
      identical_pct = 100 * mean(concordance == 2),
      partial_identical_pct = 100 * mean(concordance == 1),
      non_identical_pct = 100 * mean(concordance == 0),
      mean_allele_sharing_pct = 100 * mean(allele_share)
    ), by = ref_dev_bin]
    ans[, comparison := comparison_label]
    setcolorder(ans, c("comparison","ref_dev_bin","n_calls","identical_pct",
                      "partial_identical_pct","non_identical_pct","mean_allele_sharing_pct"))
    ans
  }

  rr_dev <- conc_by_dev(rr_m, "RNA-RNA")
  rd_dev <- conc_by_dev(rd_m, "RNA-DNA")
  dev_out <- rbindlist(list(rr_dev, rd_dev), fill = TRUE)
  write_tsv(dev_out, "A02_02_concordance_by_reference_deviation.tsv")

  rr_d1 <- rr_dev[as.character(ref_dev_bin) == "1"]
  rd_d1 <- rd_dev[as.character(ref_dev_bin) == "1"]

  logmsg("Phase 4/6: contextualizing the RNA-RNA ref-deviation=1 class by depth")

  rr_dev1_calls <- rr_m[as.character(ref_dev_bin) == "1" & is.finite(min_DP) & !is.na(DP_bin)]
  dev1_depth <- rr_dev1_calls[, .(
    n_calls = .N,
    n_technical_pairs = uniqueN(individual),
    median_min_DP = median(min_DP),
    identical_pct = 100 * mean(concordance == 2),
    partial_identical_pct = 100 * mean(concordance == 1),
    non_identical_pct = 100 * mean(concordance == 0),
    mean_allele_sharing_pct = 100 * mean(allele_share)
  ), by = DP_bin]
  write_tsv(dev1_depth, "A02_03_RNARNA_dev1_by_depth.tsv")

  # Per-pair values prevent a few large libraries from dominating the context.
  dev1_pair <- rr_dev1_calls[, .(
    n_calls = .N,
    median_min_DP = median(min_DP),
    identical_pct = 100 * mean(concordance == 2),
    partial_identical_pct = 100 * mean(concordance == 1),
    non_identical_pct = 100 * mean(concordance == 0),
    mean_allele_sharing_pct = 100 * mean(allele_share)
  ), by = individual]

  dev1_pair_hd <- rr_dev1_calls[min_DP >= 30, .(
    n_calls_DPge30 = .N,
    identical_pct_DPge30 = 100 * mean(concordance == 2),
    partial_identical_pct_DPge30 = 100 * mean(concordance == 1),
    non_identical_pct_DPge30 = 100 * mean(concordance == 0),
    mean_allele_sharing_pct_DPge30 = 100 * mean(allele_share)
  ), by = individual]

  dev1_pair <- merge(dev1_pair, dev1_pair_hd, by = "individual", all.x = TRUE, sort = FALSE)
  write_tsv(dev1_pair, "A02_04_RNARNA_dev1_per_pair.tsv")

  logmsg("Phase 5/6: characterizing partial-identical disagreements in ref-deviation=1")

  part <- rr_dev1_calls[concordance == 1]
  if (!nrow(part)) fail("No partial-identical calls found in RNA-RNA ref-deviation=1 subset.")

  ns_mat <- t(vapply(
    seq_len(nrow(part)),
    function(i) nonshared_indices(part$GT1[i], part$GT2[i]),
    FUN.VALUE = c(NA_character_, NA_character_)
  ))
  colnames(ns_mat) <- c("nonshared_GT1", "nonshared_GT2")
  part[, `:=`(
    nonshared_GT1 = ns_mat[,1],
    nonshared_GT2 = ns_mat[,2]
  )]
  part[, `:=`(
    nonshared_c1 = unname(ncopy_lu[paste(locus, nonshared_GT1, sep = "@")]),
    nonshared_c2 = unname(ncopy_lu[paste(locus, nonshared_GT2, sep = "@")])
  )]
  part[, nonshared_copy_delta := abs(nonshared_c1 - nonshared_c2)]

  tol <- 1e-8
  part[, disagreement_type := fifelse(
    !is.finite(nonshared_copy_delta), "unmapped",
    fifelse(abs(nonshared_copy_delta) <= tol, "same_copy_number_sequence_difference",
      fifelse(abs(nonshared_copy_delta - 1) <= tol, "one_repeat_unit_shift",
        fifelse(nonshared_copy_delta > 0 & nonshared_copy_delta < 1,
                "sub_repeat_unit_length_difference",
                "greater_than_one_repeat_unit_shift")
      )
    )
  )]

  part_summary <- part[, .(
    n_calls = .N,
    pct_of_dev1_partial = 100 * .N / nrow(part),
    median_min_DP = safe_median(min_DP)
  ), by = disagreement_type][order(-n_calls)]

  write_tsv(part_summary, "A02_05_RNARNA_dev1_partial_discordance.tsv")

  logmsg("Phase 6/6: DP comparison and summary")

  dp_test <- function(concordance_vec, dp_vec, label) {
    d <- data.frame(
      grp = ifelse(concordance_vec == 2, "identical", "discordant"),
      dp = as.numeric(dp_vec)
    )
    d <- d[is.finite(d$dp) & !is.na(d$grp), , drop = FALSE]
    d$grp <- factor(d$grp, levels = c("discordant","identical"))
    w <- suppressWarnings(wilcox.test(dp ~ grp, data = d, exact = FALSE))
    n1 <- sum(d$grp == "discordant")
    n2 <- sum(d$grp == "identical")
    # Cast BOTH group sizes before multiplication. With these large call counts,
    # integer multiplication can overflow in R and silently yield NA.
    denom <- as.numeric(n1) * as.numeric(n2)
    rbis <- if (n1 > 0 && n2 > 0 && is.finite(denom) && denom > 0) {
      1 - 2 * as.numeric(w$statistic) / denom
    } else {
      NA_real_
    }
    data.frame(
      comparison = label,
      n_discordant = n1,
      median_DP_discordant = median(d$dp[d$grp == "discordant"]),
      n_identical = n2,
      median_DP_identical = median(d$dp[d$grp == "identical"]),
      p_value = w$p.value,
      p_display = p_display(w$p.value),
      rank_biserial = rbis,
      stringsAsFactors = FALSE
    )
  }

  dp_out <- rbind(
    dp_test(rd$concordance, rd$DP_RNA, "RNA-DNA (RNA depth)"),
    dp_test(rr$concordance, pmin(rr$DP1, rr$DP2), "RNA-RNA (minimum replicate depth)")
  )

  add_qc(
    "rank-biserial effect sizes are finite",
    paste(sprintf("%.6f", dp_out$rank_biserial), collapse = ","),
    "two finite values",
    length(dp_out$rank_biserial) == 2L && all(is.finite(dp_out$rank_biserial))
  )

  write_tsv(dp_out, "A02_06_DP_identical_vs_discordant.tsv")

  # ------------------------------ CORE METRICS --------------------------------
  rr_d1_calls <- rr_dev1_calls
  rr_d1_hd <- rr_d1_calls[min_DP >= 30]
  d1_part_one <- part_summary[disagreement_type == "one_repeat_unit_shift", pct_of_dev1_partial]
  if (!length(d1_part_one)) d1_part_one <- NA_real_

  add_core("A02.1", "technical_replicate_pairs", uniqueN(rr$individual))
  add_core("A02.1", "RNA_DNA_sample_pairs", uniqueN(rd$RNA))
  add_core("A02.1", "RNA_RNA_dev1_calls", nrow(rr_d1_calls))
  add_core("A02.1", "RNA_RNA_dev1_identical_pct", rr_d1$identical_pct)
  add_core("A02.1", "RNA_RNA_dev1_partial_identical_pct", rr_d1$partial_identical_pct)
  add_core("A02.1", "RNA_RNA_dev1_non_identical_pct", rr_d1$non_identical_pct)
  add_core("A02.1", "RNA_RNA_dev1_mean_allele_sharing_pct", rr_d1$mean_allele_sharing_pct,
           "Descriptive context metric; does not replace genotype concordance.")

  add_core("A02.2", "RNA_RNA_dev1_DPge30_calls", nrow(rr_d1_hd))
  add_core("A02.2", "RNA_RNA_dev1_DPge30_identical_pct",
           if (nrow(rr_d1_hd)) 100 * mean(rr_d1_hd$concordance == 2) else NA)
  add_core("A02.2", "RNA_RNA_dev1_DPge30_partial_identical_pct",
           if (nrow(rr_d1_hd)) 100 * mean(rr_d1_hd$concordance == 1) else NA)
  add_core("A02.2", "RNA_RNA_dev1_DPge30_non_identical_pct",
           if (nrow(rr_d1_hd)) 100 * mean(rr_d1_hd$concordance == 0) else NA)
  add_core("A02.2", "RNA_RNA_dev1_DPge30_mean_allele_sharing_pct",
           if (nrow(rr_d1_hd)) 100 * mean(rr_d1_hd$allele_share) else NA,
           "Descriptive context metric; does not replace genotype concordance.")

  add_core("A02.3", "RNA_RNA_dev1_partial_one_repeat_shift_pct", d1_part_one)
  add_core("A02.4", "RNA_DNA_DP_median_discordant", dp_out$median_DP_discordant[1])
  add_core("A02.4", "RNA_DNA_DP_median_identical", dp_out$median_DP_identical[1])
  add_core("A02.4", "RNA_RNA_DP_median_discordant", dp_out$median_DP_discordant[2])
  add_core("A02.4", "RNA_RNA_DP_median_identical", dp_out$median_DP_identical[2])

  core <- rbindlist(core_rows, fill = TRUE)
  write_tsv(core, "A02_CORE_RESULTS.tsv")

  qc <- rbindlist(qc_rows, fill = TRUE)
  write_tsv(qc, "A02_RUN_QC.tsv")
  writeLines("Completed. See the per-check QC and core results tables.", STATUS_FILE)
}
main()
