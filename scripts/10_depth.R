# Duplicate burden, depth sensitivity and replicate imbalance
# Run from the repository root with Rscript run.R 10.

# ------------------------------ USER CONFIG -----------------------------------
FILES <- list(
  ase_balance      = prior("05", "ase_balance.txt"),
  call_VB          = input("FSIG0928/01duplication/sunlab.call_level_duplicate_impact.with_stats.tsv.gz"),
  call_R           = input("FSIG0928/01duplication/fudan.call_level_duplicate_impact.with_stats.tsv.gz"),
  library_VB       = input("FSIG0928/01duplication/sunlab.library_duplicate_metrics.tsv"),
  library_R        = input("FSIG0928/01duplication/fudan.library_duplicate_metrics.tsv"),
  dropout_by_copy  = prior("05", "ase_dropout_by_copydiff.txt"),
  dropout_by_depth = prior("05", "ase_dropout_by_depth.txt")
)

OUTDIR <- "A01_results"
HIGH_DP <- 30
ALPHA <- 0.05

EXPECTED_ASE_LIBRARIES <- 65L
EXPECTED_BIOLOGICAL_INDIVIDUALS <- 50L
EXPECTED_TECHNICAL_PAIRS <- 15L
EXPECTED_VB_LIBRARIES_ALL <- 45L
EXPECTED_R_LIBRARIES_ALL <- 147L
EXPECTED_ALL_RNA_LIBRARIES <- 192L

COHORT_VB <- "VB"
COHORT_R  <- "R"

# ------------------------------ UTILITIES -------------------------------------
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
STATUS_FILE <- file.path(OUTDIR, "A01_RUN_STATUS.txt")
LOG_FILE <- file.path(OUTDIR, "A01_run.log")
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

read_tsv <- function(path) {
  logmsg("Reading ", path)
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, open = "rt") else file(path, open = "rt")
  on.exit(close(con), add = TRUE)
  read.delim(con, header = TRUE, sep = "\t", quote = "", comment.char = "",
             check.names = FALSE, stringsAsFactors = FALSE,
             na.strings = c("NA", "NaN", ".", ""))
}

write_tsv <- function(x, name) {
  write.table(x, file.path(OUTDIR, name), sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE, na = "NA")
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  median(x)
}

safe_quantile <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  as.numeric(quantile(x, p, names = FALSE, type = 7))
}

safe_mean <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_real_)
  mean(x)
}

fmt_num <- function(x, digits = 4) {
  if (length(x) == 0 || is.na(x)) return("NA")
  formatC(x, digits = digits, format = "f")
}

fmt_pct <- function(x, digits = 2) {
  if (length(x) == 0 || is.na(x)) return("NA")
  paste0(formatC(100 * x, digits = digits, format = "f"), "%")
}

as_bool <- function(x) {
  if (is.logical(x)) return(x)
  y <- toupper(trimws(as.character(x)))
  out <- rep(NA, length(y))
  out[y %in% c("TRUE", "T", "1")] <- TRUE
  out[y %in% c("FALSE", "F", "0")] <- FALSE
  out
}

parse_two_numeric <- function(x, label = "pair") {
  one <- function(s) {
    if (is.na(s) || !nzchar(s)) return(c(NA_real_, NA_real_))
    p <- strsplit(as.character(s), "[|/]", perl = TRUE)[[1]]
    if (length(p) != 2L) return(c(NA_real_, NA_real_))
    v <- suppressWarnings(as.numeric(p))
    if (length(v) != 2L || any(!is.finite(v))) return(c(NA_real_, NA_real_))
    v
  }
  z <- t(vapply(x, one, FUN.VALUE = c(NA_real_, NA_real_)))
  colnames(z) <- paste0(label, c("1", "2"))
  z
}

summ_num <- function(x, label) {
  data.frame(
    group = label,
    n = sum(is.finite(x)),
    median = safe_median(x),
    q1 = safe_quantile(x, 0.25),
    q3 = safe_quantile(x, 0.75),
    min = if (any(is.finite(x))) min(x[is.finite(x)]) else NA_real_,
    max = if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
  )
}

same_num_na_safe <- function(a, b, tol = 0) {
  if (length(a) != length(b)) return(FALSE)
  aa <- suppressWarnings(as.numeric(a))
  bb <- suppressWarnings(as.numeric(b))
  both_missing <- is.na(aa) & is.na(bb)
  both_finite <- is.finite(aa) & is.finite(bb)
  finite_equal <- both_finite & abs(aa - bb) <= tol
  # HipSTR AB can legitimately be -Inf when the allele-bias P-value underflows
  # to zero. Equal infinities must be treated as equal rather than as QC failure.
  both_same_inf <- is.infinite(aa) & is.infinite(bb) & (sign(aa) == sign(bb))
  all(both_missing | finite_equal | both_same_inf)
}

same_chr_na_safe <- function(a, b) {
  if (length(a) != length(b)) return(FALSE)
  a <- as.character(a); b <- as.character(b)
  both_missing <- is.na(a) & is.na(b)
  both_present <- !is.na(a) & !is.na(b)
  ok <- rep(FALSE, length(a))
  ok[both_present] <- a[both_present] == b[both_present]
  all(both_missing | ok)
}

safe_weighted_mean <- function(x, w) {
  x <- suppressWarnings(as.numeric(x)); w <- suppressWarnings(as.numeric(w))
  ok <- is.finite(x) & is.finite(w) & w >= 0
  if (!any(ok) || sum(w[ok]) <= 0) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

qc_rows <- list()
add_qc <- function(check, observed, expected = NA, pass = TRUE, note = "", critical = TRUE) {
  pass_ok <- isTRUE(pass)
  pass_na <- length(pass) != 1L || is.na(pass)
  status <- if (pass_ok) "PASS" else if (pass_na) "INDETERMINATE" else "FAIL"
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
    fail("QC failed: ", check, "; status=", status, "; observed=", observed,
         "; expected=", expected, ". ", note)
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
  cat("A01 analysis v1.2 started\n", file = STATUS_FILE)
  logmsg("10_depth started")

  invisible(lapply(FILES, need_file))

  # ---- Inputs ----------------------------------------------------------------
  ase <- read_tsv(FILES$ase_balance)
  vb  <- read_tsv(FILES$call_VB)
  rr  <- read_tsv(FILES$call_R)
  lib_vb <- read_tsv(FILES$library_VB)
  lib_r  <- read_tsv(FILES$library_R)
  drop_copy  <- read_tsv(FILES$dropout_by_copy)
  drop_depth <- read_tsv(FILES$dropout_by_depth)

  req_ase <- c("individual","RNA","locus","GT_RNA","DP_RNA","PDP","minor_frac","AB","DAB","dCopy_bin","RNA_DP_bin","AB_sig")
  req_call <- c("vcf_id","sample","GT","DP","AB","DAB","PDP","GB",
                "total_overlapping_alignments","duplicate_overlapping_alignments",
                "local_duplicate_fraction")
  req_lib <- c("sample","duplicate_source","total_primary_qcpass_mapped","duplicate_primary","duplicate_rate")
  if (!all(req_ase %in% names(ase))) fail("ase_balance.txt missing columns: ", paste(setdiff(req_ase, names(ase)), collapse = ", "))
  if (!all(req_call %in% names(vb))) fail("VB call table missing columns: ", paste(setdiff(req_call, names(vb)), collapse = ", "))
  if (!all(req_call %in% names(rr))) fail("R call table missing columns: ", paste(setdiff(req_call, names(rr)), collapse = ", "))
  if (!all(req_lib %in% names(lib_vb))) fail("VB library table missing required columns")
  if (!all(req_lib %in% names(lib_r))) fail("R library table missing required columns")

  vb$cohort <- COHORT_VB
  rr$cohort <- COHORT_R
  calls <- rbind(vb[, c(req_call, "cohort")], rr[, c(req_call, "cohort")])
  lib_vb$cohort <- COHORT_VB
  lib_r$cohort <- COHORT_R
  libs <- rbind(lib_vb, lib_r)

  logmsg("Phase 1/6: call-set identity QC")
  # ---- Critical call-set identity QC -----------------------------------------
  ase_key <- paste(ase$RNA, ase$locus, sep = "@@")
  call_key <- paste(calls$sample, calls$vcf_id, sep = "@@")
  add_qc("ASE key uniqueness", anyDuplicated(ase_key), 0, anyDuplicated(ase_key) == 0)
  add_qc("Duplicate-call key uniqueness", anyDuplicated(call_key), 0, anyDuplicated(call_key) == 0)

  idx <- match(ase_key, call_key)
  add_qc("ASE calls matched to duplicate tables", sum(!is.na(idx)), nrow(ase), all(!is.na(idx)),
         "Match key = RNA sample + locus ID")

  csub <- calls[idx, c("sample","vcf_id","GT","DP","AB","DAB","PDP","GB",
                        "total_overlapping_alignments","duplicate_overlapping_alignments",
                        "local_duplicate_fraction","cohort")]
  names(csub) <- c("sample_dup","locus_dup","GT_raw","DP_dup","AB_dup","DAB_dup","PDP_raw","GB_raw",
                   "total_overlapping_alignments","duplicate_overlapping_alignments",
                   "local_duplicate_fraction","cohort")
  d <- cbind(ase, csub)

  # numeric coercion
  for (nm in c("DP_RNA","minor_frac","AB","DAB","DP_dup","AB_dup","DAB_dup",
               "total_overlapping_alignments","duplicate_overlapping_alignments","local_duplicate_fraction")) {
    d[[nm]] <- suppressWarnings(as.numeric(d[[nm]]))
  }
  libs$duplicate_rate <- suppressWarnings(as.numeric(libs$duplicate_rate))
  libs$total_primary_qcpass_mapped <- suppressWarnings(as.numeric(libs$total_primary_qcpass_mapped))
  libs$duplicate_primary <- suppressWarnings(as.numeric(libs$duplicate_primary))

  add_qc("DP agreement old ASE vs duplicate table", sum(d$DP_RNA != d$DP_dup, na.rm = TRUE), 0,
         same_num_na_safe(d$DP_RNA, d$DP_dup, tol = 0))
  add_qc("AB agreement old ASE vs duplicate table",
         sum(abs(d$AB - d$AB_dup) > 1e-12, na.rm = TRUE), 0,
         same_num_na_safe(d$AB, d$AB_dup, tol = 1e-12))
  add_qc("PDP string agreement old ASE vs duplicate table", sum(as.character(d$PDP) != as.character(d$PDP_raw), na.rm = TRUE), 0,
         same_chr_na_safe(d$PDP, d$PDP_raw))

  pdp <- parse_two_numeric(d$PDP_raw, "pdp")
  gb  <- parse_two_numeric(d$GB_raw,  "gb")
  d$pdp1 <- pdp[,1]; d$pdp2 <- pdp[,2]
  d$gb1 <- gb[,1]; d$gb2 <- gb[,2]
  denom <- d$pdp1 + d$pdp2
  d$minor_frac_recalc <- ifelse(is.finite(denom) & denom > 0, pmin(d$pdp1, d$pdp2) / denom, NA_real_)
  minor_diff <- abs(d$minor_frac - d$minor_frac_recalc)
  add_qc("minor-allele fraction agreement", sum(minor_diff > 1e-10, na.rm = TRUE), 0,
         all(minor_diff <= 1e-10 | is.na(minor_diff)))

  # Expected sample structure in the original ASE subset
  samples <- sort(unique(d$RNA))
  bio_id_samples <- sub("_[12]$", "", samples)
  d$bio_id <- sub("_[12]$", "", d$RNA)
  add_qc("ASE RNA libraries", length(samples), EXPECTED_ASE_LIBRARIES, length(samples) == EXPECTED_ASE_LIBRARIES)
  add_qc("ASE biological individuals", length(unique(bio_id_samples)), EXPECTED_BIOLOGICAL_INDIVIDUALS,
         length(unique(bio_id_samples)) == EXPECTED_BIOLOGICAL_INDIVIDUALS)
  add_qc("All RNA library metrics", nrow(libs), EXPECTED_ALL_RNA_LIBRARIES, nrow(libs) == EXPECTED_ALL_RNA_LIBRARIES)
  add_qc("VB library metrics", sum(libs$cohort == COHORT_VB), EXPECTED_VB_LIBRARIES_ALL,
         sum(libs$cohort == COHORT_VB) == EXPECTED_VB_LIBRARIES_ALL)
  add_qc("R library metrics", sum(libs$cohort == COHORT_R), EXPECTED_R_LIBRARIES_ALL,
         sum(libs$cohort == COHORT_R) == EXPECTED_R_LIBRARIES_ALL)

  # DP bins, nominal P and one global BH family across the original 57,162 calls.
  d$DP_bin_recalc <- cut(d$DP_RNA, breaks = c(-Inf,10,20,30,Inf),
                         labels = c("<10","10-19","20-29",">=30"), right = FALSE)
  add_qc("DP-bin agreement", sum(as.character(d$RNA_DP_bin) != as.character(d$DP_bin_recalc), na.rm = TRUE), 0,
         same_chr_na_safe(d$RNA_DP_bin, d$DP_bin_recalc))

  d$AB_pvalue_global <- pmin(1, pmax(0, 10^d$AB))
  d$AB_FDR_global <- p.adjust(d$AB_pvalue_global, method = "BH")
  d$nominal_sig_global <- d$AB_pvalue_global < ALPHA
  d$fdr_sig_global <- d$AB_FDR_global < ALPHA
  old_sig <- as_bool(d$AB_sig)
  add_qc("Original AB_sig reproduced", sum(old_sig != d$nominal_sig_global, na.rm = TRUE), 0,
         same_chr_na_safe(old_sig, d$nominal_sig_global))

  logmsg("Phase 2/6: A01.2-A01.3 global BH-FDR and effect size")
  dp_levels <- c("<10","10-19","20-29",">=30")
  dp_rows <- lapply(dp_levels, function(z) {
    x <- d[as.character(d$DP_bin_recalc) == z, ]
    data.frame(
      DP_bin = z,
      n_calls = nrow(x),
      median_DP = safe_median(x$DP_RNA),
      median_minor_fraction = safe_median(x$minor_frac),
      q1_minor_fraction = safe_quantile(x$minor_frac, .25),
      q3_minor_fraction = safe_quantile(x$minor_frac, .75),
      median_abs_deviation_from_half = safe_median(abs(0.5 - x$minor_frac)),
      nominal_sig_fraction = safe_mean(x$nominal_sig_global),
      global_BH_FDR_sig_fraction = safe_mean(x$fdr_sig_global)
    )
  })
  dp_summary <- do.call(rbind, dp_rows)
  write_tsv(dp_summary, "A01_02_03_DP_effect_FDR.tsv")

  add_core("A01.2", "all_calls_n", nrow(d))
  add_core("A01.2", "all_calls_nominal_sig_n", sum(d$nominal_sig_global))
  add_core("A01.2", "all_calls_nominal_sig_fraction", fmt_pct(mean(d$nominal_sig_global)))
  add_core("A01.2", "all_calls_global_BH_FDR_sig_n", sum(d$fdr_sig_global))
  add_core("A01.2", "all_calls_global_BH_FDR_sig_fraction", fmt_pct(mean(d$fdr_sig_global)))
  hd0 <- d[d$DP_RNA >= HIGH_DP, ]
  add_core("A01.2", "DP>=30_n", nrow(hd0))
  add_core("A01.2", "DP>=30_nominal_sig_fraction", fmt_pct(mean(hd0$nominal_sig_global)), "Reproduces the original ~53.4% result")
  add_core("A01.2", "DP>=30_global_BH_FDR_sig_fraction", fmt_pct(mean(hd0$fdr_sig_global)))
  add_core("A01.3", "DP>=30_median_minor_fraction", fmt_num(safe_median(hd0$minor_frac), 4))
  add_core("A01.3", "DP>=30_median_abs_deviation", fmt_num(safe_median(abs(.5 - hd0$minor_frac)), 4))

  logmsg("Phase 3/6: A01.1 duplicate burden and impact")
  # A01.1: duplicate burden and impact
  lib_summary <- rbind(
    summ_num(libs$duplicate_rate, "Pooled"),
    summ_num(libs$duplicate_rate[libs$cohort == COHORT_VB], COHORT_VB),
    summ_num(libs$duplicate_rate[libs$cohort == COHORT_R],  COHORT_R)
  )
  names(lib_summary)[2:7] <- c("n_libraries","median_duplicate_rate","q1_duplicate_rate","q3_duplicate_rate","min_duplicate_rate","max_duplicate_rate")
  write_tsv(lib_summary, "A01_01_library_duplicate_summary.tsv")

  local_summary <- rbind(
    summ_num(d$local_duplicate_fraction, "Pooled"),
    summ_num(d$local_duplicate_fraction[d$cohort == COHORT_VB], COHORT_VB),
    summ_num(d$local_duplicate_fraction[d$cohort == COHORT_R],  COHORT_R)
  )
  names(local_summary)[2:7] <- c("n_calls_with_local_metric","median_local_duplicate_fraction","q1_local_duplicate_fraction","q3_local_duplicate_fraction","min_local_duplicate_fraction","max_local_duplicate_fraction")
  write_tsv(local_summary, "A01_01_ASE_local_duplicate_summary.tsv")

  d$approx_nonduplicate_DP <- d$DP_RNA * (1 - d$local_duplicate_fraction)

  summarize_high <- function(x, label) {
    h <- x[x$DP_RNA >= HIGH_DP, ]
    surv <- h[is.finite(h$approx_nonduplicate_DP) & h$approx_nonduplicate_DP >= HIGH_DP, ]
    data.frame(
      cohort = label,
      n_high_DP = nrow(h),
      nominal_sig_fraction = safe_mean(h$nominal_sig_global),
      global_BH_FDR_sig_fraction = safe_mean(h$fdr_sig_global),
      median_local_dup_all = safe_median(h$local_duplicate_fraction),
      median_local_dup_nominal_sig = safe_median(h$local_duplicate_fraction[h$nominal_sig_global]),
      median_local_dup_nominal_nonsig = safe_median(h$local_duplicate_fraction[!h$nominal_sig_global]),
      median_local_dup_FDR_sig = safe_median(h$local_duplicate_fraction[h$fdr_sig_global]),
      median_local_dup_FDR_nonsig = safe_median(h$local_duplicate_fraction[!h$fdr_sig_global]),
      fraction_approx_nondup_DP_ge30 = if (nrow(h)) mean(h$approx_nonduplicate_DP >= HIGH_DP, na.rm = TRUE) else NA_real_,
      surviving_n = nrow(surv),
      surviving_nominal_sig_fraction = if (nrow(surv)) mean(surv$nominal_sig_global) else NA_real_,
      surviving_global_BH_FDR_sig_fraction = if (nrow(surv)) mean(surv$fdr_sig_global) else NA_real_
    )
  }
  high_dup <- rbind(
    summarize_high(d, "Pooled"),
    summarize_high(d[d$cohort == COHORT_VB, ], COHORT_VB),
    summarize_high(d[d$cohort == COHORT_R, ],  COHORT_R)
  )
  write_tsv(high_dup, "A01_01_highDP_duplicate_sensitivity.tsv")

  add_core("A01.1", "library_duplicate_rate_VB_median", fmt_pct(lib_summary$median_duplicate_rate[lib_summary$group == COHORT_VB]))
  add_core("A01.1", "library_duplicate_rate_R_median", fmt_pct(lib_summary$median_duplicate_rate[lib_summary$group == COHORT_R]))
  add_core("A01.1", "ASE_local_duplicate_fraction_pooled_median", fmt_pct(local_summary$median_local_duplicate_fraction[local_summary$group == "Pooled"]))
  add_core("A01.1", "DP>=30_approx_nondup_survival_pooled", fmt_pct(high_dup$fraction_approx_nondup_DP_ge30[high_dup$cohort == "Pooled"]), "Descriptive only")
  add_core("A01.1", "DP>=30_approx_nondup_survival_VB", fmt_pct(high_dup$fraction_approx_nondup_DP_ge30[high_dup$cohort == COHORT_VB]), "Descriptive only")
  add_core("A01.1", "DP>=30_approx_nondup_survival_R", fmt_pct(high_dup$fraction_approx_nondup_DP_ge30[high_dup$cohort == COHORT_R]), "Descriptive only")

  logmsg("Phase 4/6: A01.4 longer-allele directional bias")
  # A01.4: longer allele directional bias, using ordered GB + PDP from HipSTR.
  total_support <- d$pdp1 + d$pdp2
  d$longer_allele_fraction <- ifelse(
    !is.finite(total_support) | total_support <= 0 | !is.finite(d$gb1) | !is.finite(d$gb2) | d$gb1 == d$gb2,
    NA_real_,
    ifelse(d$gb1 > d$gb2, d$pdp1 / total_support, d$pdp2 / total_support)
  )
  d$abs_GB_difference_bp <- abs(d$gb1 - d$gb2)
  d$longer_underrepresented <- ifelse(is.finite(d$longer_allele_fraction), d$longer_allele_fraction < 0.5, NA)
  d$longer_direction <- ifelse(!is.finite(d$longer_allele_fraction), NA_integer_,
                               ifelse(d$longer_allele_fraction > .5, 1L,
                                      ifelse(d$longer_allele_fraction < .5, -1L, 0L)))
  d$imbalance_magnitude <- abs(d$longer_allele_fraction - .5)

  informative_longer <- is.finite(d$longer_allele_fraction)
  add_qc("Longer-allele informative calls", sum(informative_longer), nrow(ase),
         sum(informative_longer) == nrow(ase),
         "All original ASE calls are expected to have unequal GB lengths in this call set")

  longer_overall <- data.frame(
    n = sum(informative_longer),
    median_longer_allele_fraction = safe_median(d$longer_allele_fraction),
    q1_longer_allele_fraction = safe_quantile(d$longer_allele_fraction, .25),
    q3_longer_allele_fraction = safe_quantile(d$longer_allele_fraction, .75),
    fraction_longer_underrepresented = safe_mean(d$longer_underrepresented),
    fraction_longer_overrepresented = safe_mean(d$longer_allele_fraction > .5),
    fraction_exactly_balanced = safe_mean(d$longer_allele_fraction == .5)
  )
  write_tsv(longer_overall, "A01_04_longer_allele_overall.tsv")

  longer_by_dp <- do.call(rbind, lapply(dp_levels, function(z) {
    x <- d[as.character(d$DP_bin_recalc) == z & is.finite(d$longer_allele_fraction), ]
    data.frame(DP_bin = z, n = nrow(x),
               median_longer_allele_fraction = safe_median(x$longer_allele_fraction),
               fraction_longer_underrepresented = safe_mean(x$longer_underrepresented))
  }))
  write_tsv(longer_by_dp, "A01_04_longer_allele_by_DP.tsv")

  copy_levels <- unique(as.character(ase$dCopy_bin))
  # Preserve the intended order if these labels are present.
  intended_copy <- c("0","1","2","3","4",">=5")
  copy_levels <- c(intended_copy[intended_copy %in% copy_levels], setdiff(copy_levels, intended_copy))
  longer_by_copy <- do.call(rbind, lapply(copy_levels, function(z) {
    x <- d[as.character(d$dCopy_bin) == z & is.finite(d$longer_allele_fraction), ]
    data.frame(dCopy_bin = z, n = nrow(x),
               median_longer_allele_fraction = safe_median(x$longer_allele_fraction),
               fraction_longer_underrepresented = safe_mean(x$longer_underrepresented))
  }))
  write_tsv(longer_by_copy, "A01_04_longer_allele_by_copydiff.tsv")

  ind_ids <- unique(d$bio_id)
  ind_long <- do.call(rbind, lapply(ind_ids, function(id) {
    x <- d[d$bio_id == id & is.finite(d$longer_allele_fraction), ]
    data.frame(individual = id, n = nrow(x),
               median_longer_allele_fraction = safe_median(x$longer_allele_fraction),
               fraction_longer_underrepresented = safe_mean(x$longer_underrepresented))
  }))
  write_tsv(ind_long, "A01_04_longer_allele_by_individual.tsv")
  w_long <- suppressWarnings(wilcox.test(ind_long$median_longer_allele_fraction, mu = 0.5, exact = FALSE))

  add_core("A01.4", "informative_calls_n", sum(informative_longer))
  add_core("A01.4", "median_longer_allele_fraction", fmt_num(longer_overall$median_longer_allele_fraction, 4))
  add_core("A01.4", "fraction_longer_underrepresented", fmt_pct(longer_overall$fraction_longer_underrepresented))
  add_core("A01.4", "individual_level_median_of_median_longer_fraction", fmt_num(median(ind_long$median_longer_allele_fraction), 4))
  add_core("A01.4", "individual_level_Wilcoxon_vs_0.5_p", format(w_long$p.value, scientific = TRUE, digits = 4),
           "Individual-level sensitivity; interpret with effect size, not P alone")

  logmsg("Phase 5/6: A01.5 technical-replicate reproducibility")
  # A01.5: technical-replicate reproducibility of direction and magnitude.
  # Auto-detect _1/_2 pairs among the 65 original ASE libraries.
  # Require same locus AND same unordered GB allele-length pair in both repeats.
  split_samples <- split(samples, sub("_[12]$", "", samples))
  pair_ids <- names(Filter(function(v) any(grepl("_1$", v)) && any(grepl("_2$", v)), split_samples))
  add_qc("Technical replicate pairs detected", length(pair_ids), EXPECTED_TECHNICAL_PAIRS,
         length(pair_ids) == EXPECTED_TECHNICAL_PAIRS,
         "Auto-detected from paired _1/_2 sample names in ase_balance.txt")

  d$gb_low <- pmin(d$gb1, d$gb2)
  d$gb_high <- pmax(d$gb1, d$gb2)

  pair_tables <- list()
  pair_summary_rows <- list()
  for (id in pair_ids) {
    vv <- split_samples[[id]]
    s1 <- vv[grepl("_1$", vv)][1]
    s2 <- vv[grepl("_2$", vv)][1]
    a <- d[d$RNA == s1, c("locus","gb_low","gb_high","longer_allele_fraction","longer_direction",
                           "imbalance_magnitude","nominal_sig_global","fdr_sig_global","DP_RNA")]
    b <- d[d$RNA == s2, c("locus","gb_low","gb_high","longer_allele_fraction","longer_direction",
                           "imbalance_magnitude","nominal_sig_global","fdr_sig_global","DP_RNA")]
    z <- merge(a, b, by = "locus", suffixes = c("_1","_2"), all = FALSE)
    n_shared <- nrow(z)
    z <- z[is.finite(z$gb_low_1) & is.finite(z$gb_high_1) & is.finite(z$gb_low_2) & is.finite(z$gb_high_2) &
             z$gb_low_1 == z$gb_low_2 & z$gb_high_1 == z$gb_high_2, ]
    z$individual <- id
    z$sample1 <- s1
    z$sample2 <- s2
    pair_tables[[length(pair_tables) + 1L]] <- z

    nz <- z[z$longer_direction_1 != 0 & z$longer_direction_2 != 0 &
              !is.na(z$longer_direction_1) & !is.na(z$longer_direction_2), ]
    both_nom <- z[z$nominal_sig_global_1 & z$nominal_sig_global_2, ]
    both_fdr <- z[z$fdr_sig_global_1 & z$fdr_sig_global_2, ]
    both_nom_dir <- both_nom[both_nom$longer_direction_1 != 0 & both_nom$longer_direction_2 != 0, ]
    both_fdr_dir <- both_fdr[both_fdr$longer_direction_1 != 0 & both_fdr$longer_direction_2 != 0, ]

    rho <- if (nrow(z) >= 3) suppressWarnings(cor(z$longer_allele_fraction_1, z$longer_allele_fraction_2, method = "spearman", use = "complete.obs")) else NA_real_
    rho_mag <- if (nrow(z) >= 3) suppressWarnings(cor(z$imbalance_magnitude_1, z$imbalance_magnitude_2, method = "spearman", use = "complete.obs")) else NA_real_
    pair_summary_rows[[length(pair_summary_rows) + 1L]] <- data.frame(
      individual = id, sample1 = s1, sample2 = s2,
      n_shared_ASE_loci = n_shared,
      n_same_allele_length_pair = nrow(z),
      fraction_shared_with_same_allele_pair = if (n_shared) nrow(z)/n_shared else NA_real_,
      spearman_longer_fraction = rho,
      spearman_magnitude = rho_mag,
      median_abs_difference_longer_fraction = safe_median(abs(z$longer_allele_fraction_1 - z$longer_allele_fraction_2)),
      direction_concordance = if (nrow(nz)) mean(nz$longer_direction_1 == nz$longer_direction_2) else NA_real_,
      nominal_status_concordance = if (nrow(z)) mean(z$nominal_sig_global_1 == z$nominal_sig_global_2) else NA_real_,
      FDR_status_concordance = if (nrow(z)) mean(z$fdr_sig_global_1 == z$fdr_sig_global_2) else NA_real_,
      n_both_nominal_sig = nrow(both_nom),
      direction_concordance_both_nominal = if (nrow(both_nom_dir)) mean(both_nom_dir$longer_direction_1 == both_nom_dir$longer_direction_2) else NA_real_,
      n_both_FDR_sig = nrow(both_fdr),
      direction_concordance_both_FDR = if (nrow(both_fdr_dir)) mean(both_fdr_dir$longer_direction_1 == both_fdr_dir$longer_direction_2) else NA_real_
    )
  }
  pair_calls <- do.call(rbind, pair_tables)
  pair_summary <- do.call(rbind, pair_summary_rows)
  write_tsv(pair_summary, "A01_05_replicate_per_pair_summary.tsv")

  valid_pair <- pair_calls[is.finite(pair_calls$longer_allele_fraction_1) & is.finite(pair_calls$longer_allele_fraction_2), ]
  nonzero <- valid_pair[valid_pair$longer_direction_1 != 0 & valid_pair$longer_direction_2 != 0, ]
  both_nom <- valid_pair[valid_pair$nominal_sig_global_1 & valid_pair$nominal_sig_global_2, ]
  both_fdr <- valid_pair[valid_pair$fdr_sig_global_1 & valid_pair$fdr_sig_global_2, ]
  both_nom_dir <- both_nom[both_nom$longer_direction_1 != 0 & both_nom$longer_direction_2 != 0, ]
  both_fdr_dir <- both_fdr[both_fdr$longer_direction_1 != 0 & both_fdr$longer_direction_2 != 0, ]

  sp_frac <- suppressWarnings(cor.test(valid_pair$longer_allele_fraction_1, valid_pair$longer_allele_fraction_2,
                                        method = "spearman", exact = FALSE))
  pe_frac <- suppressWarnings(cor.test(valid_pair$longer_allele_fraction_1, valid_pair$longer_allele_fraction_2,
                                        method = "pearson"))
  sp_mag <- suppressWarnings(cor.test(valid_pair$imbalance_magnitude_1, valid_pair$imbalance_magnitude_2,
                                       method = "spearman", exact = FALSE))

  replicate_overall <- data.frame(
    technical_pairs = length(pair_ids),
    n_shared_ASE_loci_before_allele_pair_match = sum(pair_summary$n_shared_ASE_loci),
    n_same_allele_length_pair = nrow(valid_pair),
    fraction_shared_with_same_allele_pair = nrow(valid_pair) / sum(pair_summary$n_shared_ASE_loci),
    spearman_longer_fraction = unname(sp_frac$estimate),
    pearson_longer_fraction = unname(pe_frac$estimate),
    spearman_imbalance_magnitude = unname(sp_mag$estimate),
    median_abs_difference_longer_fraction = safe_median(abs(valid_pair$longer_allele_fraction_1 - valid_pair$longer_allele_fraction_2)),
    direction_concordance = if (nrow(nonzero)) mean(nonzero$longer_direction_1 == nonzero$longer_direction_2) else NA_real_,
    nominal_status_concordance = mean(valid_pair$nominal_sig_global_1 == valid_pair$nominal_sig_global_2),
    FDR_status_concordance = mean(valid_pair$fdr_sig_global_1 == valid_pair$fdr_sig_global_2),
    n_both_nominal_sig = nrow(both_nom),
    direction_concordance_both_nominal = if (nrow(both_nom_dir)) mean(both_nom_dir$longer_direction_1 == both_nom_dir$longer_direction_2) else NA_real_,
    n_both_FDR_sig = nrow(both_fdr),
    direction_concordance_both_FDR = if (nrow(both_fdr_dir)) mean(both_fdr_dir$longer_direction_1 == both_fdr_dir$longer_direction_2) else NA_real_
  )
  write_tsv(replicate_overall, "A01_05_replicate_overall.tsv")

  add_core("A01.5", "technical_pairs", length(pair_ids))
  add_core("A01.5", "same_allele_pair_replicate_calls_n", nrow(valid_pair))
  add_core("A01.5", "spearman_longer_allele_fraction", fmt_num(replicate_overall$spearman_longer_fraction, 4))
  add_core("A01.5", "median_abs_difference_longer_fraction", fmt_num(replicate_overall$median_abs_difference_longer_fraction, 4))
  add_core("A01.5", "direction_concordance_all_nonbalanced", fmt_pct(replicate_overall$direction_concordance))
  add_core("A01.5", "nominal_status_concordance", fmt_pct(replicate_overall$nominal_status_concordance))
  add_core("A01.5", "FDR_status_concordance", fmt_pct(replicate_overall$FDR_status_concordance))
  add_core("A01.5", "both_nominal_sig_n", replicate_overall$n_both_nominal_sig)
  add_core("A01.5", "direction_concordance_both_nominal", fmt_pct(replicate_overall$direction_concordance_both_nominal))
  add_core("A01.5", "both_FDR_sig_n", replicate_overall$n_both_FDR_sig)
  add_core("A01.5", "direction_concordance_both_FDR", fmt_pct(replicate_overall$direction_concordance_both_FDR))

  logmsg("Phase 6/6: A01.6 denominator clarification")
  # Confirm that the two stratifications describe the same set of dropout calls.
  if (!all(c("n","dropout_rate") %in% names(drop_copy))) fail("dropout_by_copy file must contain n and dropout_rate")
  if (!all(c("n","dropout_rate") %in% names(drop_depth))) fail("dropout_by_depth file must contain n and dropout_rate")
  drop_copy$n <- as.numeric(drop_copy$n); drop_copy$dropout_rate <- as.numeric(drop_copy$dropout_rate)
  drop_depth$n <- as.numeric(drop_depth$n); drop_depth$dropout_rate <- as.numeric(drop_depth$dropout_rate)
  dropout_overall_copy <- safe_weighted_mean(drop_copy$dropout_rate, drop_copy$n)
  dropout_overall_depth <- safe_weighted_mean(drop_depth$dropout_rate, drop_depth$n)
  dropout_delta <- if (is.finite(dropout_overall_copy) && is.finite(dropout_overall_depth))
    abs(dropout_overall_copy - dropout_overall_depth) else NA_real_
  add_qc("Dropout overall consistency: copy vs depth summaries",
         dropout_delta, "<1e-10",
         is.finite(dropout_delta) && dropout_delta < 1e-10,
         "A01.6 support check; does not invalidate A01.1-A01.5 if the two precomputed dropout summaries are incomplete.",
         critical = FALSE)
  write_tsv(data.frame(source = c("by_copydiff","by_depth"),
                       n = c(sum(drop_copy$n), sum(drop_depth$n)),
                       recomputed_overall_dropout_rate = c(dropout_overall_copy, dropout_overall_depth)),
            "A01_06_dropout_overall_check.tsv")
  add_core("A01.6", "recomputed_allelic_dropout_rate", fmt_pct(dropout_overall_copy),
           "DNA-defined length-heterozygous denominator; different from partial-identical denominator")

  # Core outputs / final QC status
  qc <- do.call(rbind, qc_rows)
  core <- do.call(rbind, core_rows)
  write_tsv(qc, "A01_RUN_QC.tsv")
  write_tsv(core, "A01_CORE_RESULTS.tsv")
  writeLines("Completed. See the per-check QC and core results tables.", STATUS_FILE)
}
main()
