# Participant-balanced agreement by alignment feature | Fig. S12 and Table S6
# Run from the repository root with Rscript run.R 13.

# ------------------------------ USER CONFIG -----------------------------------
FILES <- list(
  rna_dna = prior("04", "concordance_compared_df.txt"),
  allele  = prior("04", "allele_sequence.concordance.txt"),
  feature_sunlab = input("FSIG0928/04benchmark/sunlab.a04.locus_alignment_features.tsv.gz"),
  feature_fudan  = input("FSIG0928/04benchmark/fudan.a04.locus_alignment_features.tsv.gz")
)

OUTDIR <- "A04_results"

EXPECTED_RNADNA_PAIRS <- 65L
EXPECTED_WGS_INDIVIDUALS <- 50L
EXPECTED_ALL_FEATURE_SAMPLES <- 192L
EXPECTED_SUNLAB_FEATURE_SAMPLES <- 45L
EXPECTED_FUDAN_FEATURE_SAMPLES <- 147L
EXPECTED_LOCI <- 24013L

BOOT_B <- 1000L
BOOT_SEED <- 20261004L

COHORT_SUNLAB <- "Sunlab"
COHORT_FUDAN  <- "Fudan"

# ------------------------------ PACKAGES --------------------------------------
for (pkg in c("data.table", "ggplot2", "R.utils")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is required. Install it with install.packages('", pkg, "').", call. = FALSE)
  }
}
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------ OUTPUT / LOG ----------------------------------
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
STATUS_FILE <- file.path(OUTDIR, "A04_RUN_STATUS.txt")
LOG_FILE <- file.path(OUTDIR, "A04_run.log")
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
  if (length(miss)) fail(label, " missing required column(s): ", paste(miss, collapse = ", "))
  invisible(TRUE)
}
write_tsv <- function(x, name) {
  fwrite(x, file.path(OUTDIR, name), sep = "\t", quote = FALSE, na = "NA")
}

fmt_num <- function(x, digits = 4) {
  if (!length(x) || is.na(x) || !is.finite(x)) return("NA")
  formatC(x, digits = digits, format = "f")
}
fmt_pct <- function(x, digits = 2) {
  if (!length(x) || is.na(x) || !is.finite(x)) return("NA")
  paste0(formatC(100*x, digits = digits, format = "f"), "%")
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

qc_rows <- list()
add_qc <- function(check, observed, expected = NA, pass = TRUE, note = "", critical = TRUE) {
  pass_ok <- isTRUE(pass)
  status <- if (pass_ok) "PASS" else "FAIL"
  qc_rows[[length(qc_rows)+1L]] <<- data.frame(
    check = check, observed = as.character(observed), expected = as.character(expected),
    status = status, note = note, stringsAsFactors = FALSE
  )
  logmsg("QC [", status, "] ", check, "; observed=", observed, "; expected=", expected)
  if (!pass_ok && critical) fail("QC failed: ", check, "; observed=", observed, "; expected=", expected, ". ", note)
  invisible(pass_ok)
}

core_rows <- list()
add_core <- function(section, metric, value, note = "") {
  core_rows[[length(core_rows)+1L]] <<- data.frame(
    section = section, metric = metric, value = as.character(value), note = note,
    stringsAsFactors = FALSE
  )
}

# ------------------------------ HELPERS ---------------------------------------
parse_gt2 <- function(x) {
  one <- function(s) {
    if (is.na(s) || !nzchar(s)) return(c(NA_character_, NA_character_))
    p <- strsplit(as.character(s), "[,|/]", perl = TRUE)[[1]]
    if (length(p) != 2L) return(c(NA_character_, NA_character_))
    c(p[1], p[2])
  }
  uniq <- unique(x)
  z <- t(vapply(uniq, one, FUN.VALUE = c(NA_character_, NA_character_)))
  z <- z[match(x, uniq), , drop=FALSE]
  colnames(z) <- c("a1", "a2")
  z
}

# Resolve a narrow, auditable project-specific naming discrepancy:
# concordance may label the first member of a technical pair as SAMPLE_1, while
# the BAM @RG SM (and therefore the feature table) uses SAMPLE. An alias is
# accepted only when all of the following hold:
#   1) TARGET_1 is required by the concordance table but absent from features;
#   3) TARGET_2 exists in the concordance set, confirming a technical pair;
#   4) mapping is one-to-one.
# No fuzzy matching and no manual hard-coded sample list are used.
infer_feature_sample_aliases <- function(feature_samples, target_samples) {
  fs <- unique(as.character(feature_samples))
  ts <- unique(as.character(target_samples))
  missing_targets <- setdiff(ts, fs)
  if (!length(missing_targets)) {
    return(data.table(feature_sample = character(), canonical_RNA = character(),
                      rule = character()))
  }

  rows <- lapply(missing_targets, function(target) {
    if (!grepl("_1$", target)) return(NULL)
    base <- sub("_1$", "", target)
    sibling <- paste0(base, "_2")
    if (!(base %in% fs)) return(NULL)
    if (base %in% ts) return(NULL)
    if (!(sibling %in% ts)) return(NULL)
    data.table(feature_sample = base, canonical_RNA = target,
               rule = "unsuffixed_BAM_SM_to_concordance__1_for_confirmed_pair")
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) {
    return(data.table(feature_sample = character(), canonical_RNA = character(),
                      rule = character()))
  }
  out <- rbindlist(rows, fill = TRUE)

  if (anyDuplicated(out$feature_sample) || anyDuplicated(out$canonical_RNA)) {
    fail("Ambiguous feature-sample alias mapping; expected one-to-one aliases only.")
  }
  out[]
}

# Zero + positive quartiles. Keeps zero as a biologically/interpretable anchor.
zero_positive_quartile <- function(x) {
  out <- rep(NA_character_, length(x))
  finite <- is.finite(x)
  out[finite & x == 0] <- "0"
  pos <- which(finite & x > 0)
  if (length(pos)) {
    r <- data.table::frank(x[pos], ties.method = "average") / length(pos)
    q <- cut(r, breaks = c(-Inf, .25, .50, .75, Inf),
             labels = c("positive_Q1", "positive_Q2", "positive_Q3", "positive_Q4"),
             include.lowest = TRUE)
    out[pos] <- as.character(q)
  }
  factor(out, levels = c("0", "positive_Q1", "positive_Q2", "positive_Q3", "positive_Q4"))
}

# Ordinary quartiles via ranks, robust to tied cutpoints.
rank_quartile <- function(x, labels = c("Q1", "Q2", "Q3", "Q4")) {
  out <- rep(NA_character_, length(x))
  ok <- which(is.finite(x))
  if (length(ok)) {
    r <- data.table::frank(x[ok], ties.method = "average") / length(ok)
    q <- cut(r, breaks = c(-Inf,.25,.50,.75,Inf), labels = labels, include.lowest = TRUE)
    out[ok] <- as.character(q)
  }
  factor(out, levels = labels)
}

conc_label <- function(x) {
  factor(ifelse(x == 2, "identical", ifelse(x == 1, "partial-identical", "non-identical")),
         levels = c("identical", "partial-identical", "non-identical"))
}

depth_bin <- function(x) {
  cut(x, breaks = c(-Inf,10,20,30,Inf), labels = c("<10","10-19","20-29",">=30"), right = FALSE)
}

refdev_bin <- function(x) {
  y <- ifelse(!is.finite(x), NA_character_,
              ifelse(x == 0, "0",
              ifelse(x == 1, "1",
              ifelse(x == 2, "2",
              ifelse(x == 3, "3",
              ifelse(x == 4, "4", ">=5"))))))
  factor(y, levels = c("0","1","2","3","4",">=5"))
}

# Individual-balanced exact concordance with bootstrap over unique WGS DNA IDs.
# Within each DNA and stratum, first calculate exact rate; each DNA then has equal weight.
bootstrap_group_summary <- function(d, group_col, B = BOOT_B, seed = BOOT_SEED) {
  gname <- group_col
  x <- d[!is.na(get(gname))]
  if (!nrow(x)) return(data.table())
  x[, grp__ := as.character(get(gname))]
  ind <- x[, .(individual_exact_rate = mean(exact, na.rm = TRUE), n_calls_individual = .N),
           by = .(DNA, grp__)]
  groups <- unique(ind$grp__)
  ids <- unique(x$DNA)
  set.seed(seed)
  boot_mat <- matrix(NA_real_, nrow = B, ncol = length(groups), dimnames = list(NULL, groups))
  for (b in seq_len(B)) {
    draw <- sample(ids, length(ids), replace = TRUE)
    # Duplicates in a bootstrap draw should contribute multiple times.
    draw_dt <- data.table(DNA = draw, boot_copy = seq_along(draw))
    z <- merge(draw_dt, ind, by = "DNA", allow.cartesian = TRUE)
    tmp <- z[, .(v = mean(individual_exact_rate, na.rm = TRUE)), by = grp__]
    boot_mat[b, match(tmp$grp__, groups)] <- tmp$v
  }
  out <- x[, .(
    n_calls = .N,
    n_individuals = uniqueN(DNA),
    call_weighted_exact = mean(exact, na.rm = TRUE)
  ), by = grp__]
  ib <- ind[, .(individual_balanced_exact = mean(individual_exact_rate, na.rm = TRUE)), by = grp__]
  out <- merge(out, ib, by = "grp__", all.x = TRUE)
  out[, `:=`(
    individual_boot_ci_low = vapply(grp__, function(g) safe_quantile(boot_mat[,g], .025), numeric(1)),
    individual_boot_ci_high = vapply(grp__, function(g) safe_quantile(boot_mat[,g], .975), numeric(1))
  )]
  setnames(out, "grp__", gname)
  out[]
}

# ------------------------------ MAIN ------------------------------------------
main <- function() {
  cat("RNA alignment analysis started\n", file = STATUS_FILE)
  logmsg("13_alignment started")
  invisible(lapply(FILES, need_file))

  # Phase 1: read concordance + allele map
  logmsg("Phase 1/6: reading RNA-WGS concordance and allele map")
  rd <- fread(FILES$rna_dna, sep = "\t", header = TRUE, data.table = TRUE,
              na.strings = c("NA","NaN","."),
              colClasses = list(character = c("individual","RNA","DNA","locus","GT_RNA","GT_DNA")))
  al <- fread(FILES$allele, sep = "\t", header = TRUE, data.table = TRUE,
              na.strings = c("NA","NaN","."), colClasses = "character")
  need_cols(rd, c("RNA","DNA","locus","GT_RNA","GT_DNA","concordance","DP_RNA","DP_DNA"),
            prior("04", "concordance_compared_df.txt"))
  need_cols(al, c("locus","allele_group","ncopy"), prior("04", "allele_sequence.concordance.txt"))
  rd[, `:=`(
    RNA = as.character(RNA), DNA = as.character(DNA), locus = as.character(locus),
    concordance = as.integer(concordance), DP_RNA = as.numeric(DP_RNA), DP_DNA = as.numeric(DP_DNA)
  )]
  al[, `:=`(locus = as.character(locus), allele_group = as.character(allele_group), ncopy = as.numeric(ncopy))]

  pair_map <- unique(rd[, .(RNA, DNA)])
  add_qc("RNA-WGS pair count", nrow(pair_map), EXPECTED_RNADNA_PAIRS, nrow(pair_map) == EXPECTED_RNADNA_PAIRS,
         "Count the RNA libraries paired with WGS.")
  add_qc("unique WGS individual count", uniqueN(pair_map$DNA), EXPECTED_WGS_INDIVIDUALS,
         uniqueN(pair_map$DNA) == EXPECTED_WGS_INDIVIDUALS)
  add_qc("RNA-WGS concordance codes", paste(sort(unique(rd$concordance)), collapse=","), "0,1,2",
         setequal(na.omit(unique(rd$concordance)), c(0L,1L,2L)))

  # Deterministic PRIMARY choice: first RNA listed for each WGS DNA sample.
  pair_map[, original_order := .I]
  primary_pairs <- pair_map[order(original_order), .SD[1], by = DNA]
  primary_pairs[, primary_pair := TRUE]
  write_tsv(primary_pairs[, .(DNA, RNA, original_order)], "A04_00_primary_50_pair_map.tsv")
  add_qc("primary independent RNA-WGS pairs", nrow(primary_pairs), EXPECTED_WGS_INDIVIDUALS,
         nrow(primary_pairs) == EXPECTED_WGS_INDIVIDUALS,
         "First listed RNA per WGS individual; never selected by quality.")

  # Phase 2: read two feature tables
  logmsg("Phase 2/6: reading alignment-feature tables")
  feature_cols <- c(
    "sample","chrom","start0","end","locus_id","locus_key",
    "window_primary_alignments","core_overlapping_alignments","full_span_alignments",
    "spliced_window_alignments","spliced_core_alignments",
    "softclipped_window_alignments","softclipped_core_alignments",
    "boundary_softclipped_alignments","splice_near_boundary_alignments",
    "mapq0_window_alignments","low_mapq_window_alignments",
    "nh_tagged_window_alignments","multimapped_window_alignments",
    "duplicate_window_alignments","mean_mapq_window","mean_nm_tagged",
    "core_overlap_fraction_window","full_span_fraction_core",
    "spliced_fraction_window","spliced_fraction_core",
    "softclipped_fraction_window","softclipped_fraction_core",
    "boundary_softclip_fraction_window","splice_near_boundary_fraction_window",
    "mapq0_fraction_window","low_mapq_fraction_window",
    "nh_tagged_fraction_window","multimapped_fraction_NH_tagged",
    "duplicate_fraction_window"
  )

  read_feature <- function(path, cohort) {
    logmsg("Reading ", path)
    # data.table reads .gz directly when R.utils is installed; this is
    # cross-platform and avoids depending on an external gzip executable.
    z <- fread(path, sep = "\t", header = TRUE, data.table = TRUE,
               select = feature_cols, na.strings = c("NA","NaN","."), showProgress = TRUE)
    need_cols(z, feature_cols, basename(path))
    z[, cohort := cohort]
    z
  }

  f_vb <- read_feature(FILES$feature_sunlab, COHORT_SUNLAB)
  f_r  <- read_feature(FILES$feature_fudan,  COHORT_FUDAN)

  add_qc("Sunlab feature sample count", uniqueN(f_vb$sample), EXPECTED_SUNLAB_FEATURE_SAMPLES,
         uniqueN(f_vb$sample) == EXPECTED_SUNLAB_FEATURE_SAMPLES)
  add_qc("Fudan feature sample count", uniqueN(f_r$sample), EXPECTED_FUDAN_FEATURE_SAMPLES,
         uniqueN(f_r$sample) == EXPECTED_FUDAN_FEATURE_SAMPLES)
  add_qc("all feature sample count", uniqueN(c(f_vb$sample, f_r$sample)), EXPECTED_ALL_FEATURE_SAMPLES,
         uniqueN(c(f_vb$sample, f_r$sample)) == EXPECTED_ALL_FEATURE_SAMPLES)
  add_qc("VB locus count", uniqueN(f_vb$locus_id), EXPECTED_LOCI, uniqueN(f_vb$locus_id) == EXPECTED_LOCI)
  add_qc("R locus count", uniqueN(f_r$locus_id), EXPECTED_LOCI, uniqueN(f_r$locus_id) == EXPECTED_LOCI)
  add_qc("feature sample overlap across cohorts", length(intersect(unique(f_vb$sample), unique(f_r$sample))), 0,
         length(intersect(unique(f_vb$sample), unique(f_r$sample))) == 0)

  # Canonicalize only a narrowly defined, auditable _1 naming discrepancy.
  # In this project five Sunlab first technical replicates are named SAMPLE_1 in
  keep_rna <- unique(pair_map$RNA)
  alias_map <- infer_feature_sample_aliases(
    c(unique(f_vb$sample), unique(f_r$sample)), keep_rna
  )
  write_tsv(alias_map, "A04_00_feature_sample_alias_map.tsv")
  add_qc("feature sample aliases inferred", nrow(alias_map), "auditable one-to-one aliases", TRUE,
         note = if (nrow(alias_map)) paste(paste0(alias_map$feature_sample, "->", alias_map$canonical_RNA), collapse = ", ") else "none",
         critical = FALSE)

  if (nrow(alias_map)) {
    alias_lu <- setNames(alias_map$canonical_RNA, alias_map$feature_sample)
    f_vb[sample %chin% names(alias_lu), sample := unname(alias_lu[sample])]
    f_r[sample %chin% names(alias_lu), sample := unname(alias_lu[sample])]
  }

  # Restrict each cohort BEFORE rbind to avoid carrying all 192 x 24,013 rows
  # into the join. Raw 45/147/192 sample-count QCs above remain unchanged.
  f_vb <- f_vb[sample %chin% keep_rna]
  f_r  <- f_r[sample %chin% keep_rna]
  feat <- rbindlist(list(f_vb, f_r), use.names = TRUE)
  rm(f_vb, f_r); invisible(gc())

  unresolved_rna <- setdiff(keep_rna, unique(feat$sample))
  unexpected_feature <- setdiff(unique(feat$sample), keep_rna)
  add_qc("matched-WGS RNA samples found in feature tables", uniqueN(feat$sample), EXPECTED_RNADNA_PAIRS,
         uniqueN(feat$sample) == EXPECTED_RNADNA_PAIRS && !length(unresolved_rna) && !length(unexpected_feature),
         note = paste0("unresolved=", ifelse(length(unresolved_rna), paste(unresolved_rna, collapse = ", "), "none"),
                       "; unexpected=", ifelse(length(unexpected_feature), paste(unexpected_feature, collapse = ", "), "none")))

  # Phase 3: robustly determine locus key and join
  logmsg("Phase 3/6: joining RNA-WGS calls to alignment features")
  rd_key <- paste(rd$RNA, rd$locus, sep = "@@")
  candidates <- c("locus_id", "locus_key")
  match_fraction <- sapply(candidates, function(cc) {
    fk <- paste(feat$sample, feat[[cc]], sep = "@@")
    mean(rd_key %in% fk)
  })
  locus_join_col <- candidates[which.max(match_fraction)]
  best_match <- max(match_fraction)
  add_qc("RNA-WGS call to feature match-rate", sprintf("%.6f", best_match), ">=0.99",
         is.finite(best_match) && best_match >= .99,
         note = paste0("Auto-selected feature join column: ", locus_join_col,
                       "; locus_id=", fmt_num(match_fraction["locus_id"],6),
                       "; locus_key=", fmt_num(match_fraction["locus_key"],6)))

  if (locus_join_col == "locus_id") {
    setnames(feat, "locus_id", "locus_join")
  } else {
    setnames(feat, "locus_key", "locus_join")
  }
  feat[, `:=`(sample = as.character(sample), locus_join = as.character(locus_join))]
  if (anyDuplicated(feat[, .(sample, locus_join)])) fail("Feature table contains duplicated sample+locus join keys.")
  setkey(feat, sample, locus_join)

  d <- copy(rd)
  d[, locus_join := locus]
  d <- merge(d, feat, by.x = c("RNA","locus_join"), by.y = c("sample","locus_join"),
             all.x = TRUE, sort = FALSE)
  matched <- !is.na(d$cohort)
  add_qc("RNA-WGS rows matched to alignment features", sum(matched), nrow(d), all(matched),
         note = paste0("Unmatched rows=", sum(!matched)))

  pair_cohort <- unique(d[, .(RNA,DNA,cohort)])
  write_tsv(pair_cohort[order(cohort,RNA)], "A04_00_matched_pair_cohort_map.tsv")

  # Phase 4: genotype/locus context + primary/sensitivity flags
  logmsg("Phase 4/6: deriving genotype context and risk-feature strata")
  al_key <- paste(al$locus, al$allele_group, sep = "@@")
  if (anyDuplicated(al_key)) fail("allele_sequence.concordance.txt has duplicated locus+allele_group keys.")
  ncopy_lu <- setNames(al$ncopy, al_key)
  ref_rows <- al[allele_group == "0"]
  if (anyDuplicated(ref_rows$locus)) fail("More than one reference allele row for at least one locus.")
  ref_lu <- setNames(ref_rows$ncopy, ref_rows$locus)

  gd <- parse_gt2(d$GT_DNA)
  d[, `:=`(
    dna_i1 = gd[,1], dna_i2 = gd[,2],
    ref_copy = unname(ref_lu[locus]),
    dna_copy1 = unname(ncopy_lu[paste(locus, gd[,1], sep = "@@")]),
    dna_copy2 = unname(ncopy_lu[paste(locus, gd[,2], sep = "@@")])
  )]
  d[, `:=`(
    mapping_ok = complete.cases(ref_copy, dna_copy1, dna_copy2),
    exact = concordance == 2L,
    conc_label = conc_label(concordance),
    DP_bin = depth_bin(DP_RNA),
    locus_length_bp = as.numeric(end) - as.numeric(start0)
  )]
  d[mapping_ok == TRUE, `:=`(
    ref_dev = pmax(abs(dna_copy1-ref_copy), abs(dna_copy2-ref_copy)),
    dna_allele_copy_diff = abs(dna_copy1-dna_copy2)
  )]
  d[, ref_dev_bin := refdev_bin(ref_dev)]

  map_rate <- mean(d$mapping_ok)
  add_qc("DNA allele-index to copy-number mapping", sprintf("%.4f%%",100*map_rate), ">=99%",
         is.finite(map_rate) && map_rate >= .99)

  primary_rna <- primary_pairs$RNA
  d[, analysis_set := ifelse(RNA %in% primary_rna, "primary_50_independent", "extra_technical_replicate")]
  prim <- d[analysis_set == "primary_50_independent"]
  add_qc("primary WGS units represented in joined calls", uniqueN(prim$DNA), EXPECTED_WGS_INDIVIDUALS,
         uniqueN(prim$DNA) == EXPECTED_WGS_INDIVIDUALS)

  # Numeric coercion safeguards for features.
  feature_numeric <- setdiff(feature_cols, c("sample","chrom","locus_id","locus_key"))
  feature_numeric <- intersect(feature_numeric, names(d))
  for (nm in feature_numeric) set(d, j = nm, value = suppressWarnings(as.numeric(d[[nm]])))
  prim <- d[analysis_set == "primary_50_independent"]

  # Splicing metrics are descriptive only; with split-at-junction BAMs they may be constant 0.
  splicing_nonzero <- sum(d$spliced_window_alignments > 0, na.rm = TRUE)
  add_qc("nonzero spliced-window rows in actual HipSTR split BAMs", splicing_nonzero,
         "0 is acceptable", TRUE,
         note = "A constant-zero result is expected when split-at-junction preprocessing removed N CIGAR operations.",
         critical = FALSE)

  # Low MAPQ can be nearly redundant with NH>1 under the aligner MAPQ convention.
  corr_low_mult <- suppressWarnings(cor(prim$low_mapq_fraction_window, prim$multimapped_fraction_NH_tagged,
                                       use = "pairwise.complete.obs", method = "spearman"))
  add_core("Feature_QC", "spearman_lowMAPQ_vs_multimap", fmt_num(corr_low_mult,4),
           "If very high, multimap is primary and low-MAPQ is treated as secondary to avoid redundancy.")

  prim[, boundary_softclip_bin := zero_positive_quartile(boundary_softclip_fraction_window)]
  prim[, multimap_bin := zero_positive_quartile(multimapped_fraction_NH_tagged)]
  prim[, full_span_bin := rank_quartile(full_span_fraction_core,
                                        c("fullspan_Q1","fullspan_Q2","fullspan_Q3","fullspan_Q4"))]

  # Reapply bins to the full 65-pair sensitivity table using PRIMARY cut logic by rank is not
  # meaningful across a different population, so sensitivity uses zero/nonzero and continuous values.
  d[, boundary_softclip_present := is.finite(boundary_softclip_fraction_window) & boundary_softclip_fraction_window > 0]
  d[, multimap_present := is.finite(multimapped_fraction_NH_tagged) & multimapped_fraction_NH_tagged > 0]
  d[, any_full_span := is.finite(full_span_alignments) & full_span_alignments > 0]
  prim[, boundary_softclip_present := is.finite(boundary_softclip_fraction_window) & boundary_softclip_fraction_window > 0]
  prim[, multimap_present := is.finite(multimapped_fraction_NH_tagged) & multimapped_fraction_NH_tagged > 0]
  prim[, any_full_span := is.finite(full_span_alignments) & full_span_alignments > 0]

  # Phase 5: primary descriptive benchmark + individual bootstrap
  logmsg("Phase 5/6: primary 50-individual benchmark")

  overall_primary <- prim[, .(
    n_calls = .N,
    n_WGS_individuals = uniqueN(DNA),
    exact_fraction = mean(exact),
    partial_identical_fraction = mean(concordance == 1L),
    non_identical_fraction = mean(concordance == 0L),
    median_RNA_DP = median(DP_RNA, na.rm = TRUE),
    median_boundary_softclip_fraction = safe_median(boundary_softclip_fraction_window),
    median_multimap_fraction = safe_median(multimapped_fraction_NH_tagged),
    median_full_span_fraction_core = safe_median(full_span_fraction_core)
  )]
  write_tsv(overall_primary, "A04_01_primary_overall_benchmark.tsv")

  # Individual-balanced overall bootstrap.
  ind_overall <- prim[, .(individual_exact_rate = mean(exact), n_calls = .N), by = DNA]
  set.seed(BOOT_SEED)
  ids <- ind_overall$DNA
  boot_overall <- replicate(BOOT_B, {
    draw <- sample(ids, length(ids), replace = TRUE)
    mean(ind_overall$individual_exact_rate[match(draw, ind_overall$DNA)], na.rm = TRUE)
  })
  overall_primary[, `:=`(
    individual_balanced_exact = mean(ind_overall$individual_exact_rate),
    individual_boot_ci_low = safe_quantile(boot_overall,.025),
    individual_boot_ci_high = safe_quantile(boot_overall,.975)
  )]
  write_tsv(overall_primary, "A04_01_primary_overall_benchmark.tsv")

  by_dp <- bootstrap_group_summary(prim, "DP_bin")
  by_soft <- bootstrap_group_summary(prim, "boundary_softclip_bin")
  by_multi <- bootstrap_group_summary(prim, "multimap_bin")
  by_full <- bootstrap_group_summary(prim, "full_span_bin")
  write_tsv(by_dp, "A04_02_exact_concordance_by_DP.tsv")
  write_tsv(by_soft, "A04_03_exact_concordance_by_boundary_softclip.tsv")
  write_tsv(by_multi, "A04_04_exact_concordance_by_multimap.tsv")
  write_tsv(by_full, "A04_05_exact_concordance_by_fullspan.tsv")
  logmsg("Phase 6/6: call-weighted concordance across all 65 comparisons")
  sens65 <- d[, .(
    n_calls = .N,
    n_RNA_pairs = uniqueN(RNA),
    n_WGS_individuals = uniqueN(DNA),
    exact_fraction = mean(exact),
    partial_identical_fraction = mean(concordance == 1L),
    non_identical_fraction = mean(concordance == 0L),
    median_DP = median(DP_RNA, na.rm = TRUE),
    median_boundary_softclip_fraction = safe_median(boundary_softclip_fraction_window),
    median_multimap_fraction = safe_median(multimapped_fraction_NH_tagged),
    median_full_span_fraction_core = safe_median(full_span_fraction_core)
  ), by = cohort]
  sens65_all <- d[, .(
    n_calls = .N, n_RNA_pairs = uniqueN(RNA), n_WGS_individuals = uniqueN(DNA),
    exact_fraction = mean(exact),
    partial_identical_fraction = mean(concordance == 1L),
    non_identical_fraction = mean(concordance == 0L),
    median_DP = median(DP_RNA, na.rm = TRUE),
    median_boundary_softclip_fraction = safe_median(boundary_softclip_fraction_window),
    median_multimap_fraction = safe_median(multimapped_fraction_NH_tagged),
    median_full_span_fraction_core = safe_median(full_span_fraction_core)
  )]
  sens65_all[, cohort := "Pooled_65_pairs"]
  sens65 <- rbindlist(list(sens65_all, sens65), fill = TRUE)
  write_tsv(sens65, "A04_09_all65_pair_sensitivity.tsv")

  # Summarize concordance and contrasts between alignment strata.
  add_core("Design", "RNA_WGS_pairs_total", nrow(pair_map), "All 65 pairs are sensitivity only.")
  add_core("Design", "WGS_individuals_primary", nrow(primary_pairs), "One deterministic RNA per WGS individual.")
  add_core("Design", "feature_join_column", locus_join_col)
  add_core("Design", "feature_match_fraction", fmt_num(best_match,6))
  add_core("Design", "feature_sample_aliases_applied", nrow(alias_map),
           "See A04_00_feature_sample_alias_map.tsv; no fuzzy matching used.")
  add_core("Primary", "n_calls", nrow(prim))
  add_core("Primary", "exact_concordance_call_weighted", fmt_pct(overall_primary$exact_fraction))
  add_core("Primary", "exact_concordance_individual_balanced", fmt_pct(overall_primary$individual_balanced_exact))
  add_core("Primary", "exact_concordance_individual_boot_CI",
           paste0(fmt_pct(overall_primary$individual_boot_ci_low), " to ", fmt_pct(overall_primary$individual_boot_ci_high)))
  add_core("Feature", "median_boundary_softclip_fraction", fmt_pct(safe_median(prim$boundary_softclip_fraction_window)))
  add_core("Feature", "median_multimap_fraction", fmt_pct(safe_median(prim$multimapped_fraction_NH_tagged)))
  add_core("Feature", "median_full_span_fraction_core", fmt_pct(safe_median(prim$full_span_fraction_core)))
  add_core("Feature", "nonzero_spliced_rows_actual_split_BAM", splicing_nonzero,
           "If zero, do not fit a splicing predictor from split BAMs.")
  add_core("Feature", "lowMAPQ_multimap_spearman", fmt_num(corr_low_mult,4),
           "Redundancy check; multimap is preferred primary mapping-ambiguity metric.")

  # Compare extreme primary strata for a compact decision signal.
  get_rate <- function(tab, col, val) {
    z <- tab[as.character(get(col)) == val]
    if (!nrow(z)) return(NA_real_)
    z$individual_balanced_exact[1]
  }
  soft0 <- get_rate(by_soft, "boundary_softclip_bin", "0")
  softQ4 <- get_rate(by_soft, "boundary_softclip_bin", "positive_Q4")
  multi0 <- get_rate(by_multi, "multimap_bin", "0")
  multiQ4 <- get_rate(by_multi, "multimap_bin", "positive_Q4")
  fullQ1 <- get_rate(by_full, "full_span_bin", "fullspan_Q1")
  fullQ4 <- get_rate(by_full, "full_span_bin", "fullspan_Q4")
  add_core("RiskContrast", "boundary_softclip_Q4_minus_zero_pp", fmt_num(100*(softQ4-soft0),2),
           "Individual-balanced exact-concordance percentage-point difference.")
  add_core("RiskContrast", "multimap_Q4_minus_zero_pp", fmt_num(100*(multiQ4-multi0),2),
           "Individual-balanced exact-concordance percentage-point difference.")
  add_core("RiskContrast", "fullspan_Q4_minus_Q1_pp", fmt_num(100*(fullQ4-fullQ1),2),
           "Positive values mean better concordance with stronger full-span support.")

  qc <- rbindlist(qc_rows, fill = TRUE)
  core <- rbindlist(core_rows, fill = TRUE)
  write_tsv(qc, "A04_RUN_QC.tsv")
  write_tsv(core, "A04_CORE_RESULTS.tsv")
  writeLines("Completed. See the per-check QC and core results tables.", STATUS_FILE)
}
main()

# Fig. S12
local({
  library(ggplot2)

  read_strata <- function(file) {
    file <- file.path("A04_results",file)
    if (!file.exists(file)) stop("Missing input: ", file)
    read.delim(file, stringsAsFactors = FALSE, check.names = FALSE)
  }
  dp <- read_strata("A04_02_exact_concordance_by_DP.tsv")
  soft <- read_strata("A04_03_exact_concordance_by_boundary_softclip.tsv")
  multi <- read_strata("A04_04_exact_concordance_by_multimap.tsv")
  full <- read_strata("A04_05_exact_concordance_by_fullspan.tsv")
  make_panel <- function(d, key_col, key_order, tick_labels, panel_id, panel_title) {
    idx <- match(key_order, d[[key_col]])
    if (anyNA(idx)) stop("Missing stratum in ", panel_title)
    z <- d[idx, , drop = FALSE]
    z$order <- seq_along(key_order)
    z$panel_id <- panel_id
    z$panel <- paste0(panel_id, "  ", panel_title)
    z$tick <- tick_labels
    z$x_key <- paste0(panel_id, "_", sprintf("%02d", z$order))
    data.frame(
      panel_id = z$panel_id,
      panel = z$panel,
      order = z$order,
      x_key = z$x_key,
      tick = z$tick,
      concordance = 100 * z$individual_balanced_exact,
      ci_low = 100 * z$individual_boot_ci_low,
      ci_high = 100 * z$individual_boot_ci_high,
      n_calls = z$n_calls,
      n_individuals = z$n_individuals,
      stringsAsFactors = FALSE
    )
  }

  plot_dt <- rbind(
    make_panel(
      dp, "DP_bin",
      c("<10", "10-19", "20-29", ">=30"),
      c("<10", "10\u201319", "20\u201329", "\u226530"),
      "A", "RNA read depth"
    ),
    make_panel(
      soft, "boundary_softclip_bin",
      c("0", "positive_Q1", "positive_Q2", "positive_Q3", "positive_Q4"),
      c("Zero", "Nonzero\nQ1", "Nonzero\nQ2", "Nonzero\nQ3", "Nonzero\nQ4"),
      "B", "Boundary soft clipping"
    ),
    make_panel(
      multi, "multimap_bin",
      c("0", "positive_Q1", "positive_Q2", "positive_Q3", "positive_Q4"),
      c("Zero", "Nonzero\nQ1", "Nonzero\nQ2", "Nonzero\nQ3", "Nonzero\nQ4"),
      "C", "Multimapping"
    ),
    make_panel(
      full, "full_span_bin",
      c("fullspan_Q1", "fullspan_Q2", "fullspan_Q3", "fullspan_Q4"),
      c("Q1\n(lowest)", "Q2", "Q3", "Q4\n(highest)"),
      "D", "Full-span read support"
    )
  )

  panel_levels <- c(
    "A  RNA read depth",
    "B  Boundary soft clipping",
    "C  Multimapping",
    "D  Full-span read support"
  )
  plot_dt$panel <- factor(plot_dt$panel, levels = panel_levels)
  plot_dt$x_key <- factor(plot_dt$x_key, levels = plot_dt$x_key)
  label_map <- setNames(plot_dt$tick, as.character(plot_dt$x_key))

  p <- ggplot(plot_dt, aes(x = x_key, y = concordance, group = 1)) +
    geom_line(linewidth = 0.45) +
    geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.13, linewidth = 0.45) +
    geom_point(size = 2.0) +
    facet_wrap(~panel, ncol = 2, scales = "free_x") +
    scale_x_discrete(labels = label_map, drop = TRUE) +
    scale_y_continuous(
      breaks = seq(90, 98, 2),
      expand = expansion(mult = c(0.02, 0.04))
    ) +
    coord_cartesian(ylim = c(89, 98.5)) +
    labs(
      x = NULL,
      y = "RNA-WGS genotype concordance (%)"
    ) +
    theme_bw(base_size = 10.5) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      strip.background = element_rect(fill = "grey92", colour = "grey45", linewidth = 0.4),
      strip.text = element_text(face = "bold", hjust = 0, margin = margin(4, 4, 4, 4)),
      axis.text.x = element_text(size = 8.4, lineheight = 0.9),
      axis.title.y = element_text(margin = margin(r = 7)),
      panel.spacing = grid::unit(0.9, "lines"),
      plot.margin = margin(7, 9, 7, 7)
    )

  ggsave("FigS12.pdf",
         p, width = 7.2, height = 5.5, units = "in", device = cairo_pdf)
})
