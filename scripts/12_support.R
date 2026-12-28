# Allele observation counts and exact sequence confirmation
# Run from the repository root with Rscript run.R 12.

# ------------------------------ CONFIG ----------------------------------------
FILES <- list(
  gt = prior("06", "GT.copynumber.txt"),
  allele = prior("06", "allele_sequence.txt"),
  forensic = prior("06", "forensic_parameters.txt"),
  sampleinfo = input("VBsampleinfo.xlsx"),
  concordance = prior("04", "concordance_compared_df.txt"),
  concordance_allele = prior("04", "allele_sequence.concordance.txt")
)

OUTDIR <- "A03_results"

EXPECTED_PSTR <- 24013L
EXPECTED_UNRELATED <- 167L
EXPECTED_TECH_PAIRS <- 25L
EXPECTED_RNADNA_PAIRS <- 65L
EXPECTED_WGS_SAMPLES <- 50L

# ------------------------------ PACKAGES --------------------------------------
required_pkgs <- c("data.table", "readxl")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Missing required package(s): ", paste(missing_pkgs, collapse = ", "),
       ". Install before running.", call. = FALSE)
}

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

# ------------------------------ UTILITIES -------------------------------------
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

STATUS_FILE <- file.path(OUTDIR, "A03_RUN_STATUS.txt")
LOG_FILE <- file.path(OUTDIR, "A03_run.log")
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
  fwrite(x, file.path(OUTDIR, name), sep = "\t", quote = FALSE, na = "NA")
}

fmt_pct <- function(x, digits = 2) {
  if (!length(x) || is.na(x) || !is.finite(x)) return("NA")
  paste0(formatC(x, digits = digits, format = "f"), "%")
}

fmt_num <- function(x, digits = 3) {
  if (!length(x) || is.na(x) || !is.finite(x)) return("NA")
  formatC(x, digits = digits, format = "f")
}

safe_rate <- function(num, den) {
  ifelse(den > 0, num / den, NA_real_)
}

split_gt <- function(x) {
  if (length(x) != 1L || is.na(x) || !nzchar(trimws(x))) return(character(0))
  p <- trimws(strsplit(as.character(x), ",", fixed = TRUE)[[1]])
  p[nzchar(p)]
}

parse_gt2_matrix <- function(x, label) {
  uniq <- unique(x)
  out <- t(vapply(uniq, function(s) {
    p <- split_gt(s)
    if (length(p) != 2L) c(NA_character_, NA_character_) else p
  }, FUN.VALUE = c(NA_character_, NA_character_)))
  out <- out[match(x, uniq), , drop=FALSE]
  colnames(out) <- c("a1", "a2")
  bad <- sum(!is.na(x) & nzchar(trimws(as.character(x))) & !complete.cases(out))
  if (bad > 0) fail(label, ": ", bad, " non-missing genotype strings could not be parsed into exactly two alleles.")
  out
}

read_legacy_sheet <- function(path, sheet) {
  # read_excel() consumes the first worksheet row, then the first data row is
  # promoted to the actual column names.
  x <- as.data.frame(read_excel(path, sheet = sheet))
  if (nrow(x) < 2L) fail("Sheet '", sheet, "' has too few rows.")
  hdr <- as.character(unlist(x[1, ], use.names = FALSE))
  if (any(is.na(hdr) | !nzchar(hdr))) {
    fail("Sheet '", sheet, "' has missing values in the legacy header row.")
  }
  colnames(x) <- make.unique(hdr)
  x <- x[-1, , drop = FALSE]
  x[] <- lapply(x, function(z) as.character(z))
  x
}

allele_support_class <- function(count, freq) {
  fcase(
    is.na(count) | is.na(freq), "not_in_unrelated_catalog_counts",
    freq > 0.01, "AF>1%",
    count == 1, "singleton",
    count == 2, "doubleton",
    count >= 3 & freq <= 0.01, "count>=3 & AF<=1%",
    default = "other"
  )
}

locus_support_class <- function(second_count, commonNa) {
  fcase(
    commonNa >= 2, "common-supported (>1%)",
    second_count == 1, "singleton-supported",
    second_count == 2, "doubleton-supported",
    second_count >= 3, ">=3-count rare-supported",
    default = "unclassified"
  )
}

class_levels <- c("singleton", "doubleton", "count>=3 & AF<=1%", "AF>1%")
locus_class_levels <- c("singleton-supported", "doubleton-supported",
                        ">=3-count rare-supported", "common-supported (>1%)")

qc_rows <- list()
add_qc <- function(check, observed, expected = NA, pass = TRUE, note = "", critical = TRUE) {
  ok <- isTRUE(pass)
  qc_rows[[length(qc_rows) + 1L]] <<- data.frame(
    check = check, observed = as.character(observed), expected = as.character(expected),
    status = if (ok) "PASS" else "FAIL", note = note, stringsAsFactors = FALSE
  )
  logmsg("QC [", if (ok) "PASS" else "FAIL", "] ", check,
         "; observed=", observed, "; expected=", expected)
  if (!ok && critical) fail("QC failed: ", check, ". ", note)
  invisible(ok)
}

core_rows <- list()
add_core <- function(section, metric, value, note = "") {
  core_rows[[length(core_rows) + 1L]] <<- data.frame(
    section = section, metric = metric, value = as.character(value),
    note = note, stringsAsFactors = FALSE
  )
}

# ------------------------------ MAIN ------------------------------------------
main <- function() {
  cat("A03 catalog robustness analysis v1 started\n", file = STATUS_FILE)
  logmsg("12_support started")
  invisible(lapply(FILES, need_file))

  # Phase 1: input and sample maps
  logmsg("Phase 1/7: reading inputs and sample maps")

  gt <- fread(FILES$gt, sep = "\t", header = TRUE, data.table = TRUE,
              na.strings = c("NA", "NaN", ""), colClasses = "character",
              check.names = FALSE)
  allele <- fread(FILES$allele, sep = "\t", header = TRUE, data.table = TRUE,
                  na.strings = c("NA", "NaN", ""), colClasses = "character")
  fp <- fread(FILES$forensic, sep = "\t", header = TRUE, data.table = TRUE,
              na.strings = c("NA", "NaN", ""))
  cc <- fread(
    FILES$concordance, sep = "\t", header = TRUE, data.table = TRUE,
    na.strings = c("NA", "NaN", ""),
    colClasses = list(
      character = c("individual", "RNA", "DNA", "locus", "GT_RNA", "GT_DNA")
    )
  )
  ca <- fread(FILES$concordance_allele, sep = "\t", header = TRUE, data.table = TRUE,
              na.strings = c("NA", "NaN", ""), colClasses = "character")

  need_cols(gt, "locus", prior("06", "GT.copynumber.txt"))
  need_cols(allele, c("locus", "allele_group", "sequence", "ncopy", "ncopy_label"), prior("06", "allele_sequence.txt"))
  need_cols(fp, c("locus", "N", "Na", "commonNa", "PIC"), prior("06", "forensic_parameters.txt"))
  need_cols(cc, c("RNA", "DNA", "locus", "GT_RNA", "GT_DNA"), prior("04", "concordance_compared_df.txt"))
  need_cols(ca, c("locus", "allele_group", "sequence", "ncopy"), prior("04", "allele_sequence.concordance.txt"))

  unrelated <- read_legacy_sheet(FILES$sampleinfo, "unrelated_individuals")
  reps <- read_legacy_sheet(FILES$sampleinfo, "repeatability")
  need_cols(unrelated, "ID", "VBsampleinfo.xlsx / unrelated_individuals")
  need_cols(reps, c("individual", "R1", "R2"), "VBsampleinfo.xlsx / repeatability")

  unrelated_ids <- unique(unrelated$ID[!is.na(unrelated$ID) & nzchar(unrelated$ID)])
  reps <- reps[!is.na(reps$R1) & !is.na(reps$R2) & nzchar(reps$R1) & nzchar(reps$R2), , drop = FALSE]

  add_qc("unrelated individual count", length(unrelated_ids), EXPECTED_UNRELATED,
         length(unrelated_ids) == EXPECTED_UNRELATED)
  add_qc("technical replicate pair count", nrow(reps), EXPECTED_TECH_PAIRS,
         nrow(reps) == EXPECTED_TECH_PAIRS)

  missing_unrelated <- setdiff(unrelated_ids, names(gt))
  missing_rep_samples <- setdiff(unique(c(reps$R1, reps$R2)), names(gt))
  add_qc("unrelated samples present in GT.copynumber.txt",
         paste0(length(unrelated_ids) - length(missing_unrelated), "/", length(unrelated_ids)),
         "all", length(missing_unrelated) == 0,
         note = paste(missing_unrelated, collapse = ", "))
  add_qc("technical-replicate samples present in GT.copynumber.txt",
         paste0(length(unique(c(reps$R1, reps$R2))) - length(missing_rep_samples), "/",
                length(unique(c(reps$R1, reps$R2)))),
         "all", length(missing_rep_samples) == 0,
         note = paste(missing_rep_samples, collapse = ", "))

  add_qc("GT.copynumber locus count", uniqueN(gt$locus), EXPECTED_PSTR,
         uniqueN(gt$locus) == EXPECTED_PSTR)
  add_qc("forensic_parameters locus count", uniqueN(fp$locus), EXPECTED_PSTR,
         uniqueN(fp$locus) == EXPECTED_PSTR)

  # Phase 2: exact global allele counts among unrelated individuals
  logmsg("Phase 2/7: rebuilding exact per-allele counts from unrelated individuals")

  gt_unrel_mat <- as.matrix(gt[, ..unrelated_ids])
  loci <- gt$locus

  count_list <- vector("list", nrow(gt))
  for (i in seq_len(nrow(gt))) {
    vals <- gt_unrel_mat[i, ]
    vals <- vals[!is.na(vals) & nzchar(vals)]
    if (!length(vals)) next
    alv <- unlist(strsplit(vals, ",", fixed = TRUE), use.names = FALSE)
    alv <- trimws(alv[nzchar(alv)])
    tb <- sort(table(alv), decreasing = TRUE)
    count_list[[i]] <- data.table(
      locus = loci[i],
      allele_label = names(tb),
      count = as.integer(tb),
      N = as.integer(sum(tb))
    )
  }
  ac <- rbindlist(count_list, use.names = TRUE, fill = TRUE)
  if (!nrow(ac)) fail("No allele counts were reconstructed.")

  ac[, frequency := count / N]
  setorder(ac, locus, -count, allele_label)
  ac[, allele_rank := seq_len(.N), by = locus]
  ac[, max_count := max(count), by = locus]
  ac[, is_max_count_allele := count == max_count]
  ac[, support_class := allele_support_class(count, frequency)]

  # Map the exact RNA catalog allele label to sequence/copy number.
  allele[, key := paste(locus, ncopy_label, sep = "@")]
  if (anyDuplicated(allele$key)) {
    dup <- allele$key[duplicated(allele$key)][1]
    fail("allele_sequence.txt contains duplicated locus@ncopy_label key: ", dup)
  }
  seq_lu <- setNames(allele$sequence, allele$key)
  ncopy_lu <- setNames(allele$ncopy, allele$key)

  ac[, key := paste(locus, allele_label, sep = "@")]
  ac[, sequence := unname(seq_lu[key])]
  ac[, ncopy := unname(ncopy_lu[key])]
  allele_map_rate <- mean(!is.na(ac$sequence) & !is.na(ac$ncopy))
  add_qc("catalog allele-label mapping to allele_sequence.txt",
         sprintf("%.4f%%", 100 * allele_map_rate), "100%",
         is.finite(allele_map_rate) && allele_map_rate == 1)

  # Exact sequence should identify one catalog allele within each locus.
  dup_seq <- ac[!is.na(sequence), .N, by = .(locus, sequence)][N > 1]
  add_qc("unique locus+sequence among observed catalog alleles",
         nrow(dup_seq), "0 duplicated keys", nrow(dup_seq) == 0,
         note = if (nrow(dup_seq)) paste(head(paste(dup_seq$locus, dup_seq$sequence, sep = "@"), 5), collapse = "; ") else "")

  # Locus-level support: the second-highest allele count is the minimum evidence
  # that makes a locus polymorphic.
  ls <- ac[, {
    o <- order(-count, allele_label)
    z <- .SD[o]
    .(
      N_recomputed = z$N[1],
      Na_recomputed = .N,
      commonNa_recomputed = sum(z$frequency > 0.01),
      major_allele_label = z$allele_label[1],
      major_count = z$count[1],
      major_frequency = z$frequency[1],
      second_allele_label = if (.N >= 2) z$allele_label[2] else NA_character_,
      second_allele_count = if (.N >= 2) z$count[2] else NA_integer_,
      second_allele_frequency = if (.N >= 2) z$frequency[2] else NA_real_
    )
  }, by = locus]
  ls[, support_class := locus_support_class(second_allele_count, commonNa_recomputed)]

  # Phase 3: exact reproduction of the original polymorphism summary
  logmsg("Phase 3/7: reproducing catalog statistics")

  fp2 <- copy(fp)
  fp2[, `:=`(
    N = as.numeric(N),
    Na = as.numeric(Na),
    commonNa = as.numeric(commonNa),
    PIC = as.numeric(PIC)
  )]

  check <- merge(ls, fp2[, .(locus, N, Na, commonNa, PIC)], by = "locus", all = TRUE, sort = FALSE)
  add_qc("locus join between recomputed counts and forensic_parameters",
         nrow(check), EXPECTED_PSTR,
         nrow(check) == EXPECTED_PSTR && !anyNA(check$locus))

  n_mismatch_N <- check[is.na(N) | N_recomputed != N, .N]
  n_mismatch_Na <- check[is.na(Na) | Na_recomputed != Na, .N]
  n_mismatch_common <- check[is.na(commonNa) | commonNa_recomputed != commonNa, .N]

  add_qc("recomputed N matches forensic_parameters", n_mismatch_N, "0 mismatches", n_mismatch_N == 0)
  add_qc("recomputed Na matches forensic_parameters", n_mismatch_Na, "0 mismatches", n_mismatch_Na == 0)
  add_qc("recomputed commonNa matches forensic_parameters", n_mismatch_common, "0 mismatches", n_mismatch_common == 0)

  n_pstr <- check[Na_recomputed >= 2, .N]
  n_common_pstr <- check[commonNa_recomputed >= 2, .N]
  n_hp_original <- check[Na >= 3 & PIC >= 0.5, .N]
  n_hp_common <- check[Na >= 3 & PIC >= 0.5 & commonNa_recomputed >= 2, .N]
  n_hp_not_common <- n_hp_original - n_hp_common

  add_qc("permissive pSTR count (Na>=2)", n_pstr, EXPECTED_PSTR, n_pstr == EXPECTED_PSTR)

  ls <- merge(
    ls,
    fp2[, .(locus, N, Na, commonNa, PIC)],
    by = "locus", all.x = TRUE, sort = FALSE
  )
  ls[, highly_polymorphic_original := Na >= 3 & PIC >= 0.5]
  ls[, highly_polymorphic_and_common := highly_polymorphic_original & commonNa_recomputed >= 2]

  locus_summary <- ls[, .(
    n_loci = .N,
    pct_catalog = 100 * .N / nrow(ls)
  ), by = support_class]
  locus_summary[, support_class := factor(support_class, levels = locus_class_levels)]
  setorder(locus_summary, support_class)

  write_tsv(ac[, .(
    locus, allele_label, sequence, ncopy, count, N, frequency,
    allele_rank, is_max_count_allele, support_class
  )], "A03_01_allele_support_spectrum.tsv")

  write_tsv(ls, "A03_02_catalog_locus_support.tsv")
  write_tsv(locus_summary, "A03_03_locus_support_class_summary.tsv")

  hp_overlap <- data.table(
    metric = c(
      "original_highly_polymorphic_Na>=3_PIC>=0.5",
      "highly_polymorphic_also_common_supported",
      "highly_polymorphic_not_common_supported"
    ),
    n_loci = c(n_hp_original, n_hp_common, n_hp_not_common)
  )
  write_tsv(hp_overlap, "A03_04_highly_polymorphic_overlap.tsv")

  # Phase 4: RNA-RNA technical replicate allele confirmation
  logmsg("Phase 4/7: technical-replicate confirmation of catalog alleles")

  rep_parts <- vector("list", nrow(reps))
  for (p in seq_len(nrow(reps))) {
    r1 <- reps$R1[p]
    r2 <- reps$R2[p]
    ind <- reps$individual[p]

    v1 <- gt[[r1]]
    v2 <- gt[[r2]]
    both <- which(!is.na(v1) & nzchar(v1) & !is.na(v2) & nzchar(v2))
    if (!length(both)) next

    # Count each different sequence once within a given pair and locus.
    # The ncopy membership check is separate from exact sequence support.
    pair_alleles <- function(gt) {
      vals <- strsplit(gt[both], ",", fixed=TRUE)
      labels <- trimws(unlist(vals, use.names=FALSE))
      loc <- rep(loci[both], lengths(vals))
      unique(data.table(locus=loc[nzchar(labels)], allele_label=labels[nzchar(labels)]))[!is.na(allele_label)]
    }
    t1 <- pair_alleles(v1)
    t2 <- pair_alleles(v2)
    by_locus <- function(tbl, column) paste(tbl$locus,tbl[[column]],sep="@")
    t1[, ncopy := unname(ncopy_lu[by_locus(t1,"allele_label")])]
    t2[, ncopy := unname(ncopy_lu[by_locus(t2,"allele_label")])]
    u <- unique(rbind(t1,t2))
    k <- by_locus(u,"allele_label")
    klen <- by_locus(u,"ncopy")
    u[, `:=`(pair_id=ind,R1=r1,R2=r2,
            seen_R1=k %in% by_locus(t1,"allele_label"),
            seen_R2=k %in% by_locus(t2,"allele_label"),
            length_supported=!is.na(ncopy) & klen %in% by_locus(t1,"ncopy") & klen %in% by_locus(t2,"ncopy"))]
    u[,exact_supported := seen_R1 & seen_R2]
    setcolorder(u,c("pair_id","R1","R2","locus","allele_label","seen_R1","seen_R2",
                    "exact_supported","ncopy","length_supported"))
    rep_parts[[p]] <- u
  }

  rep_ev <- rbindlist(rep_parts, use.names = TRUE, fill = TRUE)
  if (!nrow(rep_ev)) fail("No technical-replicate allele evidence was generated.")

  rep_ev <- merge(
    rep_ev,
    ac[, .(locus, allele_label, global_count = count, global_N = N,
           global_frequency = frequency, global_support_class = support_class,
           sequence)],
    by = c("locus", "allele_label"), all.x = TRUE, sort = FALSE
  )
  rep_ev[, global_support_class := ifelse(
    is.na(global_support_class), "not_in_unrelated_catalog_counts", global_support_class
  )]

  rep_classifiable <- rep_ev[global_support_class %in% class_levels]
  rep_summary <- rep_classifiable[, .(
    n_pair_locus_allele_instances = .N,
    n_unique_catalog_alleles_evaluated = uniqueN(paste(locus, allele_label, sep = "@")),
    exact_supported_n = sum(exact_supported),
    exact_confirmation_rate = mean(exact_supported),
    length_supported_n = sum(length_supported),
    length_confirmation_rate = mean(length_supported)
  ), by = global_support_class]

  catalog_allele_den <- ac[support_class %in% class_levels, .(
    n_catalog_alleles = .N
  ), by = support_class]
  rep_summary <- merge(
    rep_summary, catalog_allele_den,
    by.x = "global_support_class", by.y = "support_class",
    all = TRUE, sort = FALSE
  )
  rep_summary[, evaluable_unique_allele_fraction := safe_rate(
    n_unique_catalog_alleles_evaluated, n_catalog_alleles
  )]
  rep_summary[, global_support_class := factor(global_support_class, levels = class_levels)]
  setorder(rep_summary, global_support_class)

  write_tsv(rep_ev, "A03_05_RNARNA_allele_confirmation_instances.tsv")
  write_tsv(rep_summary, "A03_06_RNARNA_confirmation_summary.tsv")

  # Phase 5: matched WGS exact-sequence confirmation
  logmsg("Phase 5/7: matched-WGS confirmation of RNA catalog alleles")

  cc[, `:=`(
    RNA = as.character(RNA), DNA = as.character(DNA), locus = as.character(locus),
    GT_RNA = as.character(GT_RNA), GT_DNA = as.character(GT_DNA)
  )]
  add_qc("RNA-DNA pair count in concordance table", uniqueN(cc$RNA), EXPECTED_RNADNA_PAIRS,
         uniqueN(cc$RNA) == EXPECTED_RNADNA_PAIRS)
  add_qc("unique WGS sample count in concordance table", uniqueN(cc$DNA), EXPECTED_WGS_SAMPLES,
         uniqueN(cc$DNA) == EXPECTED_WGS_SAMPLES)

  ca[, key := paste(locus, allele_group, sep = "@")]
  if (anyDuplicated(ca$key)) {
    fail("allele_sequence.concordance.txt contains duplicated locus@allele_group keys.")
  }
  ca_seq_lu <- setNames(ca$sequence, ca$key)
  ca_ncopy_lu <- setNames(ca$ncopy, ca$key)

  rg <- parse_gt2_matrix(cc$GT_RNA, "GT_RNA")
  dg <- parse_gt2_matrix(cc$GT_DNA, "GT_DNA")

  cc[, `:=`(
    r_i1 = rg[,1], r_i2 = rg[,2],
    d_i1 = dg[,1], d_i2 = dg[,2]
  )]
  cc[, `:=`(
    r_s1 = unname(ca_seq_lu[paste(locus, r_i1, sep = "@")]),
    r_s2 = unname(ca_seq_lu[paste(locus, r_i2, sep = "@")]),
    d_s1 = unname(ca_seq_lu[paste(locus, d_i1, sep = "@")]),
    d_s2 = unname(ca_seq_lu[paste(locus, d_i2, sep = "@")]),
    r_n1 = unname(ca_ncopy_lu[paste(locus, r_i1, sep = "@")]),
    r_n2 = unname(ca_ncopy_lu[paste(locus, r_i2, sep = "@")]),
    d_n1 = unname(ca_ncopy_lu[paste(locus, d_i1, sep = "@")]),
    d_n2 = unname(ca_ncopy_lu[paste(locus, d_i2, sep = "@")])
  )]

  cc_map_ok <- complete.cases(cc[, .(r_s1, r_s2, d_s1, d_s2, r_n1, r_n2, d_n1, d_n2)])
  cc_map_rate <- mean(cc_map_ok)
  add_qc("concordance allele-index to sequence/copy mapping",
         sprintf("%.4f%%", 100 * cc_map_rate), "100%",
         is.finite(cc_map_rate) && cc_map_rate == 1)

  ccm <- cc[cc_map_ok == TRUE]

  # Two RNA alleles per RNA-DNA genotype row -> unique allele instances.
  w1 <- ccm[, .(
    RNA, DNA, locus,
    RNA_sequence = r_s1, RNA_ncopy = r_n1,
    DNA_sequence1 = d_s1, DNA_sequence2 = d_s2,
    DNA_ncopy1 = d_n1, DNA_ncopy2 = d_n2
  )]
  w2 <- ccm[, .(
    RNA, DNA, locus,
    RNA_sequence = r_s2, RNA_ncopy = r_n2,
    DNA_sequence1 = d_s1, DNA_sequence2 = d_s2,
    DNA_ncopy1 = d_n1, DNA_ncopy2 = d_n2
  )]
  wgs <- unique(rbindlist(list(w1, w2), use.names = TRUE))
  wgs[, exact_sequence_supported := RNA_sequence == DNA_sequence1 | RNA_sequence == DNA_sequence2]
  wgs[, copy_number_supported := RNA_ncopy == DNA_ncopy1 | RNA_ncopy == DNA_ncopy2]

  # Map an RNA sequence observed in concordance data back to its global catalog
  # frequency among unrelated individuals.
  global_seq <- ac[, .(
    locus, RNA_sequence = sequence, allele_label,
    global_count = count, global_N = N, global_frequency = frequency,
    global_support_class = support_class, global_ncopy = ncopy
  )]
  wgs <- merge(wgs, global_seq, by = c("locus", "RNA_sequence"), all.x = TRUE, sort = FALSE)
  wgs[, global_support_class := ifelse(
    is.na(global_support_class), "not_in_unrelated_catalog_counts", global_support_class
  )]

  # The 15 duplicate RNA libraries sharing a WGS sample should not double-weight
  # the primary WGS validation. Collapse to unique DNA sample x locus x allele.
  wgs_collapsed <- wgs[, .(
    n_RNA_libraries_observed = uniqueN(RNA),
    exact_sequence_supported = all(exact_sequence_supported),
    copy_number_supported = all(copy_number_supported),
    allele_label = {
      z <- na.omit(unique(allele_label))
      if (length(z)) z[1] else NA_character_
    },
    global_count = {
      z <- na.omit(unique(global_count))
      if (length(z)) z[1] else NA_integer_
    },
    global_N = {
      z <- na.omit(unique(global_N))
      if (length(z)) z[1] else NA_integer_
    },
    global_frequency = {
      z <- na.omit(unique(global_frequency))
      if (length(z)) z[1] else NA_real_
    },
    global_support_class = {
      z <- unique(global_support_class)
      z[1]
    },
    global_ncopy = {
      z <- na.omit(unique(global_ncopy))
      if (length(z)) z[1] else NA_character_
    }
  ), by = .(DNA, locus, RNA_sequence)]

  wgs_classifiable <- wgs_collapsed[global_support_class %in% class_levels]
  wgs_summary <- wgs_classifiable[, .(
    n_DNA_locus_allele_instances = .N,
    n_unique_catalog_alleles_evaluated = uniqueN(paste(locus, RNA_sequence, sep = "@")),
    exact_supported_n = sum(exact_sequence_supported),
    exact_confirmation_rate = mean(exact_sequence_supported),
    copy_supported_n = sum(copy_number_supported),
    copy_number_confirmation_rate = mean(copy_number_supported)
  ), by = global_support_class]

  wgs_summary <- merge(
    wgs_summary, catalog_allele_den,
    by.x = "global_support_class", by.y = "support_class",
    all = TRUE, sort = FALSE
  )
  wgs_summary[, evaluable_unique_allele_fraction := safe_rate(
    n_unique_catalog_alleles_evaluated, n_catalog_alleles
  )]
  wgs_summary[, global_support_class := factor(global_support_class, levels = class_levels)]
  setorder(wgs_summary, global_support_class)

  write_tsv(wgs, "A03_07_WGS_confirmation_RNA_library_instances.tsv")
  write_tsv(wgs_collapsed, "A03_08_WGS_confirmation_unique_DNA_instances.tsv")
  write_tsv(wgs_summary, "A03_09_WGS_confirmation_summary.tsv")

  # Phase 6: add evaluation coverage to locus table
  logmsg("Phase 6/7: building locus-level evidence table")

  rep_locus <- rep_classifiable[, .(
    RNARNA_evaluable_instances = .N,
    RNARNA_exact_supported_instances = sum(exact_supported),
    RNARNA_exact_confirmation_rate = mean(exact_supported),
    RNARNA_length_supported_instances = sum(length_supported),
    RNARNA_length_confirmation_rate = mean(length_supported)
  ), by = locus]

  wgs_locus <- wgs_classifiable[, .(
    WGS_evaluable_instances = .N,
    WGS_exact_supported_instances = sum(exact_sequence_supported),
    WGS_exact_confirmation_rate = mean(exact_sequence_supported),
    WGS_copy_supported_instances = sum(copy_number_supported),
    WGS_copy_confirmation_rate = mean(copy_number_supported)
  ), by = locus]

  locus_evidence <- merge(ls, rep_locus, by = "locus", all.x = TRUE, sort = FALSE)
  locus_evidence <- merge(locus_evidence, wgs_locus, by = "locus", all.x = TRUE, sort = FALSE)
  write_tsv(locus_evidence, "A03_10_catalog_locus_evidence.tsv")

  # Phase 7: core results/report/QC
  logmsg("Phase 7/7: writing core results and report")

  loc_count <- function(cl) {
    z <- locus_summary[as.character(support_class) == cl, n_loci]
    if (length(z)) z[1] else 0L
  }
  rep_rate <- function(cl, col = "exact_confirmation_rate") {
    z <- rep_summary[as.character(global_support_class) == cl, get(col)]
    if (length(z)) z[1] else NA_real_
  }
  rep_n <- function(cl) {
    z <- rep_summary[as.character(global_support_class) == cl, n_pair_locus_allele_instances]
    if (length(z)) z[1] else 0L
  }
  wgs_rate <- function(cl, col = "exact_confirmation_rate") {
    z <- wgs_summary[as.character(global_support_class) == cl, get(col)]
    if (length(z)) z[1] else NA_real_
  }
  wgs_n <- function(cl) {
    z <- wgs_summary[as.character(global_support_class) == cl, n_DNA_locus_allele_instances]
    if (length(z)) z[1] else 0L
  }

  add_core("A03.1", "permissive_pSTR_Na_ge_2", n_pstr)
  add_core("A03.1", "common_supported_pSTR_commonNa_ge_2", n_common_pstr)
  add_core("A03.1", "rare_supported_pSTR", n_pstr - n_common_pstr)
  add_core("A03.1", "highly_polymorphic_original_Na_ge_3_PIC_ge_0.5", n_hp_original)
  add_core("A03.1", "highly_polymorphic_also_common_supported", n_hp_common)
  add_core("A03.1", "highly_polymorphic_not_common_supported", n_hp_not_common,
           "Number of highly polymorphic loci lacking two alleles above the frequency cutoff.")

  for (cl in locus_class_levels) {
    add_core("A03.2", paste0("loci_", gsub("[^A-Za-z0-9]+", "_", cl)), loc_count(cl))
  }

  for (cl in class_levels) {
    key <- gsub("[^A-Za-z0-9]+", "_", cl)
    add_core("A03.3", paste0("RNARNA_", key, "_instances"), rep_n(cl))
    add_core("A03.3", paste0("RNARNA_", key, "_exact_confirmation_rate"), rep_rate(cl))
    add_core("A03.3", paste0("RNARNA_", key, "_length_confirmation_rate"),
             rep_rate(cl, "length_confirmation_rate"))
    add_core("A03.4", paste0("WGS_", key, "_instances"), wgs_n(cl))
    add_core("A03.4", paste0("WGS_", key, "_exact_confirmation_rate"), wgs_rate(cl))
    add_core("A03.4", paste0("WGS_", key, "_copy_number_confirmation_rate"),
             wgs_rate(cl, "copy_number_confirmation_rate"))
  }

  core <- rbindlist(core_rows, fill = TRUE)
  write_tsv(core, "A03_CORE_RESULTS.tsv")

  qc <- rbindlist(qc_rows, fill = TRUE)
  write_tsv(qc, "A03_RUN_QC.tsv")
  writeLines("Completed. See the per-check QC and core results tables.", STATUS_FILE)
}
main()
