# Intergenic annotations, sequence support and alignment risk
# Run from the repository root with Rscript run.R 14.

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required. Install with install.packages('data.table').")
  }
})
library(data.table)

# 0. Input tables and study-specific checks
FILES <- list(
  annotation = prior("02", "STR_annotation_group.txt"),
  a03_evidence = prior("12", "A03_results/A03_10_catalog_locus_evidence.tsv"),
  a03_support = prior("12", "A03_results/A03_02_catalog_locus_support.tsv"),
  a04_sunlab = input("FSIG0928/04benchmark/sunlab.a04.locus_alignment_features.tsv.gz"),
  a04_fudan  = input("FSIG0928/04benchmark/fudan.a04.locus_alignment_features.tsv.gz")
)

OUTDIR <- "A07_intergenic_light_audit"

EXPECTED_TOTAL_LOCI <- 24013L
EXPECTED_TRUE_INTERGENIC <- 573L
STRICT_EXPECTED_COUNTS <- TRUE

# Intronic loci are used only as an empirical reference distribution for A07
# alignment-risk percentile flags. These are A07 flags, NOT A04 thresholds.
RISK_Q_LOW  <- 0.10
RISK_Q_HIGH <- 0.90

# 1. HELPERS
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(OUTDIR, "A07_run.log")
log_con <- file(log_file, open = "wt")
logmsg <- function(...) {
  z <- paste0(format(Sys.time(), "%F %T"), "  ", paste0(..., collapse = ""))
  cat(z, "\n")
  cat(z, "\n", file = log_con)
  flush(log_con)
}

write_tsv <- function(x, name) {
  fwrite(x, file.path(OUTDIR, name), sep = "\t", quote = FALSE, na = "NA")
}

need_cols <- function(x, cols, label) {
  miss <- setdiff(cols, names(x))
  if (length(miss)) stop(label, " missing required columns: ", paste(miss, collapse = ", "))
}

as_num <- function(x) suppressWarnings(as.numeric(x))

safe_ratio <- function(num, den) {
  out <- rep(NA_real_, length(num))
  ok <- is.finite(num) & is.finite(den) & den > 0
  out[ok] <- num[ok] / den[ok]
  out
}

pct <- function(x) 100 * x

fmt_num <- function(x, digits = 4) {
  ifelse(is.finite(x), formatC(x, digits = digits, format = "f"), "NA")
}

fmt_pct <- function(x, digits = 2) {
  ifelse(is.finite(x), paste0(formatC(100*x, digits = digits, format = "f"), "%"), "NA")
}

q_safe <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  as.numeric(quantile(x, probs = p, na.rm = TRUE, names = FALSE, type = 7))
}

median_safe <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  median(x)
}

IQR_q <- function(x, p) q_safe(x, p)

bool_sum <- function(x) sum(x %in% TRUE, na.rm = TRUE)

# rank percentile relative to finite reference values; 0..1.
ref_percentile <- function(x, ref) {
  ref <- ref[is.finite(ref)]
  if (!length(ref)) return(rep(NA_real_, length(x)))
  f <- ecdf(ref)
  out <- rep(NA_real_, length(x))
  ok <- is.finite(x)
  out[ok] <- f(x[ok])
  out
}

qc <- data.table(
  check = character(),
  observed = character(),
  expected = character(),
  pass = logical(),
  note = character()
)
add_qc <- function(check, observed, expected, pass, note = "") {
  qc <<- rbind(qc, data.table(
    check = as.character(check), observed = as.character(observed),
    expected = as.character(expected), pass = as.logical(pass), note = as.character(note)
  ))
}

for (nm in names(FILES)) {
  p <- FILES[[nm]]
  if (nm == "a03_support" && !file.exists(p)) next
  if (!file.exists(p)) stop("Cannot find input: ", nm, " = ", p)
}

logmsg("A07 started")

# 2. ANNOTATION: LOCK THE 573 TARGET LOCI AND CONTROL GROUPS
logmsg("Reading annotation: ", FILES$annotation)
ann <- fread(FILES$annotation, sep = "\t", header = TRUE, na.strings = c("NA", "", "."))
need_cols(ann, c("locus","final_group","biotype","intergenic_subtype"), "annotation")

if (anyDuplicated(ann$locus)) stop("annotation contains duplicated locus IDs")

ann[, audit_group := fifelse(
  final_group == "intergenic" & intergenic_subtype == "intergenic_true", "intergenic_true",
  fifelse(final_group == "intergenic" & intergenic_subtype == "gene_proximal", "gene_proximal",
  fifelse(final_group == "intergenic" & intergenic_subtype == "ncRNA_exonic", "ncRNA_exonic",
  fifelse(final_group == "intergenic" & intergenic_subtype == "ncRNA_associated", "ncRNA_associated",
  fifelse(final_group == "intron", "intron", "other_genic")))))
]

n_total <- nrow(ann)
n_true <- ann[audit_group == "intergenic_true", .N]
n_noann <- ann[is.na(biotype), .N]
same_573 <- identical(
  sort(ann[is.na(biotype), locus]),
  sort(ann[audit_group == "intergenic_true", locus])
)

add_qc("annotation total loci", n_total, EXPECTED_TOTAL_LOCI,
       n_total == EXPECTED_TOTAL_LOCI,
       "Full catalog represented in STR_annotation_group.txt")
add_qc("intergenic_true loci", n_true, EXPECTED_TRUE_INTERGENIC,
       n_true == EXPECTED_TRUE_INTERGENIC,
       "A07 target set")
add_qc("NoAnnotation equals intergenic_true", paste0(n_noann, "; identical=", same_573),
       paste0(EXPECTED_TRUE_INTERGENIC, "; identical=TRUE"),
       n_noann == EXPECTED_TRUE_INTERGENIC && isTRUE(same_573),
       "Confirms the historical 573-locus link")

if (STRICT_EXPECTED_COUNTS && (!qc[1, pass] || !qc[2, pass] || !qc[3, pass])) {
  write_tsv(qc, "A07_00_RUN_QC.tsv")
  stop("Annotation safeguards failed. See A07_00_RUN_QC.tsv")
}

ann_counts <- ann[, .N, by = .(final_group, audit_group)][order(final_group, audit_group)]
write_tsv(ann_counts, "A07_01_annotation_group_counts.tsv")

# Four primary groups used for group-level A07 comparisons.
primary_groups <- c("intergenic_true", "gene_proximal", "ncRNA_exonic", "intron")
ann_primary <- ann[audit_group %chin% primary_groups,
                   .(locus, final_group, biotype, intergenic_subtype, audit_group)]

logmsg("Reading A03 locus evidence: ", FILES$a03_evidence)
a03 <- fread(FILES$a03_evidence, sep = "\t", header = TRUE, na.strings = c("NA", "NaN", "."))
need_cols(a03, c(
  "locus","support_class","N","Na","commonNa","PIC",
  "second_allele_count","second_allele_frequency",
  "highly_polymorphic_original","highly_polymorphic_and_common",
  "RNARNA_evaluable_instances","RNARNA_exact_supported_instances","RNARNA_exact_confirmation_rate",
  "WGS_evaluable_instances","WGS_exact_supported_instances","WGS_exact_confirmation_rate"
), "A03 evidence")

if (anyDuplicated(a03$locus)) stop("A03 evidence contains duplicated locus IDs")

add_qc("A03 evidence locus count", nrow(a03), EXPECTED_TOTAL_LOCI,
       nrow(a03) == EXPECTED_TOTAL_LOCI,
       "No A03 statistics are recalculated")
add_qc("annotation/A03 locus identity", length(intersect(ann$locus, a03$locus)), EXPECTED_TOTAL_LOCI,
       setequal(ann$locus, a03$locus),
       "Must be one-to-one before stratification")

# Optional exact cross-check against A03_02 support table.
if (file.exists(FILES$a03_support)) {
  a03s <- fread(FILES$a03_support, sep = "\t", header = TRUE, na.strings = c("NA", "NaN", "."))
  need_cols(a03s, c("locus","support_class","N","Na","commonNa","PIC"), "A03 support")
  setkey(a03s, locus); setkey(a03, locus)
  cc <- a03s[a03, on = "locus", nomatch = 0L]
  same_support <- nrow(cc) == nrow(a03) && all(cc$support_class == cc$i.support_class, na.rm = FALSE)
  same_N <- nrow(cc) == nrow(a03) && all(cc$N == cc$i.N, na.rm = FALSE)
  same_Na <- nrow(cc) == nrow(a03) && all(cc$Na == cc$i.Na, na.rm = FALSE)
  same_commonNa <- nrow(cc) == nrow(a03) && all(cc$commonNa == cc$i.commonNa, na.rm = FALSE)
  same_PIC <- nrow(cc) == nrow(a03) && isTRUE(all.equal(cc$PIC, cc$i.PIC, tolerance = 1e-12, check.attributes = FALSE))
  add_qc("A03_10 vs A03_02 support fields", paste(same_support, same_N, same_Na, same_commonNa, same_PIC, sep = "/"),
         "TRUE/TRUE/TRUE/TRUE/TRUE",
         all(c(same_support, same_N, same_Na, same_commonNa, same_PIC)),
         "Cross-check only; A03_10 remains the evidence source")
  rm(a03s, cc); invisible(gc())
}

# Attach annotation groups.
a03g <- merge(ann_primary, a03, by = "locus", all.x = TRUE, sort = FALSE)
add_qc("A03 evidence complete in primary groups", sum(!is.na(a03g$support_class)), nrow(ann_primary),
       sum(!is.na(a03g$support_class)) == nrow(ann_primary), "")

# Preserve the exact A03 support-class labels dynamically.
support_dist <- a03g[, .(
  n_loci = .N
), by = .(audit_group, support_class)][order(audit_group, -n_loci)]
support_dist[, pct_within_group := 100 * n_loci / sum(n_loci), by = audit_group]
write_tsv(support_dist, "A07_02_A03_support_class_by_group.tsv")

# A03 evidence summary by group; instance-weighted confirmation is a stratified
a03_summary <- a03g[, .(
  n_loci = .N,
  median_N = median_safe(as_num(N)),
  median_Na = median_safe(as_num(Na)),
  median_commonNa = median_safe(as_num(commonNa)),
  median_PIC = median_safe(as_num(PIC)),
  median_second_allele_frequency = median_safe(as_num(second_allele_frequency)),
  highly_polymorphic_original_n = bool_sum(highly_polymorphic_original),
  highly_polymorphic_and_common_n = bool_sum(highly_polymorphic_and_common),
  RNARNA_evaluable_loci = sum(as_num(RNARNA_evaluable_instances) > 0, na.rm = TRUE),
  RNARNA_evaluable_instances = sum(as_num(RNARNA_evaluable_instances), na.rm = TRUE),
  RNARNA_exact_supported_instances = sum(as_num(RNARNA_exact_supported_instances), na.rm = TRUE),
  RNARNA_exact_instance_weighted_rate = safe_ratio(
    sum(as_num(RNARNA_exact_supported_instances), na.rm = TRUE),
    sum(as_num(RNARNA_evaluable_instances), na.rm = TRUE)
  ),
  median_RNARNA_locus_exact_rate = median_safe(as_num(RNARNA_exact_confirmation_rate)[as_num(RNARNA_evaluable_instances) > 0]),
  WGS_evaluable_loci = sum(as_num(WGS_evaluable_instances) > 0, na.rm = TRUE),
  WGS_evaluable_instances = sum(as_num(WGS_evaluable_instances), na.rm = TRUE),
  WGS_exact_supported_instances = sum(as_num(WGS_exact_supported_instances), na.rm = TRUE),
  WGS_exact_instance_weighted_rate = safe_ratio(
    sum(as_num(WGS_exact_supported_instances), na.rm = TRUE),
    sum(as_num(WGS_evaluable_instances), na.rm = TRUE)
  ),
  median_WGS_locus_exact_rate = median_safe(as_num(WGS_exact_confirmation_rate)[as_num(WGS_evaluable_instances) > 0])
), by = audit_group][order(match(audit_group, primary_groups))]
write_tsv(a03_summary, "A07_03_A03_evidence_summary_by_group.tsv")

# 4. A04 ALIGNMENT FEATURES: READ ONLY A SMALL COLUMN SUBSET, AGGREGATE LOCALLY
feature_cols <- c(
  "sample", "locus_id",
  "window_primary_alignments", "core_overlapping_alignments", "full_span_alignments",
  "boundary_softclipped_alignments",
  "low_mapq_window_alignments",
  "nh_tagged_window_alignments", "multimapped_window_alignments"
)

aggregate_feature_file <- function(path, cohort_label) {
  logmsg("Reading selected A04 columns from ", cohort_label, ": ", path)
  z <- fread(path, sep = "\t", header = TRUE, select = feature_cols,
             na.strings = c("NA","NaN","."), showProgress = TRUE)
  need_cols(z, feature_cols, paste0("A04 ", cohort_label))
  if (anyNA(z$locus_id)) stop("Missing locus_id in A04 ", cohort_label)

  # Coerce only the numeric columns needed here.
  num_cols <- setdiff(feature_cols, c("sample","locus_id"))
  z[, (num_cols) := lapply(.SD, as_num), .SDcols = num_cols]

  n_samples <- uniqueN(z$sample)
  n_loci <- uniqueN(z$locus_id)
  expected_rows <- as.double(n_samples) * as.double(n_loci)
  add_qc(paste0(cohort_label, " A04 sample count"), n_samples, "recorded; no fixed A07 expectation", TRUE, "")
  add_qc(paste0(cohort_label, " A04 locus count"), n_loci, EXPECTED_TOTAL_LOCI,
         n_loci == EXPECTED_TOTAL_LOCI, "")
  add_qc(paste0(cohort_label, " A04 rectangular sample-locus rows"), nrow(z), expected_rows,
         as.double(nrow(z)) == expected_rows,
         "A04 extractor is expected to retain zero-coverage locus rows")

  # Aggregate counts first. Weighted rates below are then exact ratios of counts,
  # avoiding instability from averaging per-library fractions at sparse loci.
  g <- z[, .(
    cohort = cohort_label,
    n_libraries = uniqueN(sample),
    n_window_observed_libraries = sum(window_primary_alignments > 0, na.rm = TRUE),
    n_core_observed_libraries = sum(core_overlapping_alignments > 0, na.rm = TRUE),
    n_fullspan_positive_libraries = sum(full_span_alignments > 0, na.rm = TRUE),
    total_window_primary_alignments = sum(window_primary_alignments, na.rm = TRUE),
    total_core_overlapping_alignments = sum(core_overlapping_alignments, na.rm = TRUE),
    total_full_span_alignments = sum(full_span_alignments, na.rm = TRUE),
    total_boundary_softclipped_alignments = sum(boundary_softclipped_alignments, na.rm = TRUE),
    total_low_mapq_alignments = sum(low_mapq_window_alignments, na.rm = TRUE),
    total_nh_tagged_alignments = sum(nh_tagged_window_alignments, na.rm = TRUE),
    total_multimapped_alignments = sum(multimapped_window_alignments, na.rm = TRUE)
  ), by = locus_id]

  g[, window_observed_library_fraction := safe_ratio(n_window_observed_libraries, n_libraries)]
  g[, core_observed_library_fraction := safe_ratio(n_core_observed_libraries, n_libraries)]
  g[, fullspan_positive_library_fraction := safe_ratio(n_fullspan_positive_libraries, n_core_observed_libraries)]
  g[, fullspan_alignment_fraction_core := safe_ratio(total_full_span_alignments, total_core_overlapping_alignments)]
  g[, boundary_softclip_alignment_fraction_window := safe_ratio(total_boundary_softclipped_alignments, total_window_primary_alignments)]
  g[, low_mapq_alignment_fraction_window := safe_ratio(total_low_mapq_alignments, total_window_primary_alignments)]
  g[, nh_multimap_fraction_tagged := safe_ratio(total_multimapped_alignments, total_nh_tagged_alignments)]

  rm(z); invisible(gc())
  g
}

sun <- aggregate_feature_file(FILES$a04_sunlab, "Sunlab")
fud <- aggregate_feature_file(FILES$a04_fudan, "Fudan")

# Save compact cohort-locus summaries for reproducibility; these are much smaller
# than the original sample-locus A04 files and can be kept locally if desired.
cohort_locus <- rbindlist(list(sun, fud), use.names = TRUE, fill = TRUE)
write_tsv(cohort_locus, "A07_04_A04_compact_cohort_locus_summary.tsv.gz")

# Combined across cohorts, preserving cohort-observation information.
setnames(cohort_locus, "locus_id", "locus")
combined <- cohort_locus[, .(
  n_cohorts = uniqueN(cohort),
  observed_in_sunlab = any(cohort == "Sunlab" & n_core_observed_libraries > 0),
  observed_in_fudan = any(cohort == "Fudan" & n_core_observed_libraries > 0),
  total_libraries = sum(n_libraries),
  n_window_observed_libraries = sum(n_window_observed_libraries),
  n_core_observed_libraries = sum(n_core_observed_libraries),
  n_fullspan_positive_libraries = sum(n_fullspan_positive_libraries),
  total_window_primary_alignments = sum(total_window_primary_alignments),
  total_core_overlapping_alignments = sum(total_core_overlapping_alignments),
  total_full_span_alignments = sum(total_full_span_alignments),
  total_boundary_softclipped_alignments = sum(total_boundary_softclipped_alignments),
  total_low_mapq_alignments = sum(total_low_mapq_alignments),
  total_nh_tagged_alignments = sum(total_nh_tagged_alignments),
  total_multimapped_alignments = sum(total_multimapped_alignments)
), by = locus]

combined[, observed_in_both_cohorts := observed_in_sunlab & observed_in_fudan]
combined[, window_observed_library_fraction := safe_ratio(n_window_observed_libraries, total_libraries)]
combined[, core_observed_library_fraction := safe_ratio(n_core_observed_libraries, total_libraries)]
combined[, fullspan_positive_library_fraction := safe_ratio(n_fullspan_positive_libraries, n_core_observed_libraries)]
combined[, fullspan_alignment_fraction_core := safe_ratio(total_full_span_alignments, total_core_overlapping_alignments)]
combined[, boundary_softclip_alignment_fraction_window := safe_ratio(total_boundary_softclipped_alignments, total_window_primary_alignments)]
combined[, low_mapq_alignment_fraction_window := safe_ratio(total_low_mapq_alignments, total_window_primary_alignments)]
combined[, nh_multimap_fraction_tagged := safe_ratio(total_multimapped_alignments, total_nh_tagged_alignments)]
combined[, nh_tag_available := total_nh_tagged_alignments > 0]

add_qc("combined A04 locus count", nrow(combined), EXPECTED_TOTAL_LOCI,
       nrow(combined) == EXPECTED_TOTAL_LOCI && setequal(combined$locus, ann$locus),
       "Use the same catalog for annotation and alignment features.")

# 5. ALIGNMENT-RISK REFERENCE: INTRON DISTRIBUTION ONLY, NO NEW A04 MODEL
aln <- merge(ann_primary, combined, by = "locus", all.x = TRUE, sort = FALSE)
add_qc("alignment evidence complete in primary groups", sum(!is.na(aln$total_libraries)), nrow(ann_primary),
       sum(!is.na(aln$total_libraries)) == nrow(ann_primary), "")

intr <- aln[audit_group == "intron"]
if (!nrow(intr)) stop("No intronic reference loci found")

thresholds <- data.table(
  metric = c(
    "core_observed_library_fraction",
    "fullspan_positive_library_fraction",
    "fullspan_alignment_fraction_core",
    "boundary_softclip_alignment_fraction_window",
    "nh_multimap_fraction_tagged",
    "low_mapq_alignment_fraction_window"
  )
)
thresholds[, q10 := vapply(metric, function(m) q_safe(intr[[m]], RISK_Q_LOW), numeric(1))]
thresholds[, q50 := vapply(metric, function(m) q_safe(intr[[m]], 0.50), numeric(1))]
thresholds[, q90 := vapply(metric, function(m) q_safe(intr[[m]], RISK_Q_HIGH), numeric(1))]
thresholds[, reference_group := "intron"]
thresholds[, note := "A07 empirical reference quantiles; not A04 benchmark thresholds"]
write_tsv(thresholds, "A07_05_intron_alignment_reference_quantiles.tsv")

# Continuous percentile ranks relative to intron controls. High percentile = high
# value for that feature; for full-span/coverage, LOW percentiles are the risk end.
aln[, core_coverage_pctile_vs_intron := ref_percentile(core_observed_library_fraction, intr$core_observed_library_fraction)]
aln[, fullspan_library_pctile_vs_intron := ref_percentile(fullspan_positive_library_fraction, intr$fullspan_positive_library_fraction)]
aln[, fullspan_alignment_pctile_vs_intron := ref_percentile(fullspan_alignment_fraction_core, intr$fullspan_alignment_fraction_core)]
aln[, boundary_softclip_pctile_vs_intron := ref_percentile(boundary_softclip_alignment_fraction_window, intr$boundary_softclip_alignment_fraction_window)]
aln[, multimap_pctile_vs_intron := ref_percentile(nh_multimap_fraction_tagged, intr$nh_multimap_fraction_tagged)]
aln[, lowmapq_pctile_vs_intron := ref_percentile(low_mapq_alignment_fraction_window, intr$low_mapq_alignment_fraction_window)]

# Transparent A07-only flags based on intron q10/q90. Flags require the relevant
# denominator to exist; otherwise NA rather than FALSE.
thr_lookup <- function(m, qcol) thresholds[thresholds$metric == m][[qcol]][1]

q10_core <- thr_lookup("core_observed_library_fraction", "q10")
q10_full_lib <- thr_lookup("fullspan_positive_library_fraction", "q10")
q10_full_aln <- thr_lookup("fullspan_alignment_fraction_core", "q10")
q90_bound <- thr_lookup("boundary_softclip_alignment_fraction_window", "q90")
q90_multi <- thr_lookup("nh_multimap_fraction_tagged", "q90")
q90_lowmq <- thr_lookup("low_mapq_alignment_fraction_window", "q90")

aln[, low_core_coverage_flag := fifelse(is.finite(core_observed_library_fraction), core_observed_library_fraction <= q10_core, NA)]
aln[, low_fullspan_library_flag := fifelse(is.finite(fullspan_positive_library_fraction), fullspan_positive_library_fraction <= q10_full_lib, NA)]
aln[, low_fullspan_alignment_flag := fifelse(is.finite(fullspan_alignment_fraction_core), fullspan_alignment_fraction_core <= q10_full_aln, NA)]
aln[, high_boundary_softclip_flag := fifelse(is.finite(boundary_softclip_alignment_fraction_window), boundary_softclip_alignment_fraction_window >= q90_bound, NA)]
aln[, high_multimap_flag := fifelse(is.finite(nh_multimap_fraction_tagged), nh_multimap_fraction_tagged >= q90_multi, NA)]
aln[, high_lowmapq_flag := fifelse(is.finite(low_mapq_alignment_fraction_window), low_mapq_alignment_fraction_window >= q90_lowmq, NA)]

# Alignment summary by group. No p-values: emphasize effect size/proportions.
alignment_summary <- aln[, .(
  n_loci = .N,
  observed_any_core_n = sum(n_core_observed_libraries > 0, na.rm = TRUE),
  observed_in_both_cohorts_n = sum(observed_in_both_cohorts %in% TRUE, na.rm = TRUE),
  median_core_observed_library_fraction = median_safe(core_observed_library_fraction),
  q25_core_observed_library_fraction = IQR_q(core_observed_library_fraction, 0.25),
  q75_core_observed_library_fraction = IQR_q(core_observed_library_fraction, 0.75),
  median_fullspan_positive_library_fraction = median_safe(fullspan_positive_library_fraction),
  median_fullspan_alignment_fraction_core = median_safe(fullspan_alignment_fraction_core),
  median_boundary_softclip_alignment_fraction_window = median_safe(boundary_softclip_alignment_fraction_window),
  median_nh_multimap_fraction_tagged = median_safe(nh_multimap_fraction_tagged),
  median_low_mapq_alignment_fraction_window = median_safe(low_mapq_alignment_fraction_window),
  low_core_coverage_n = sum(low_core_coverage_flag %in% TRUE, na.rm = TRUE),
  low_core_coverage_evaluable_n = sum(!is.na(low_core_coverage_flag)),
  low_fullspan_library_n = sum(low_fullspan_library_flag %in% TRUE, na.rm = TRUE),
  low_fullspan_library_evaluable_n = sum(!is.na(low_fullspan_library_flag)),
  low_fullspan_alignment_n = sum(low_fullspan_alignment_flag %in% TRUE, na.rm = TRUE),
  low_fullspan_alignment_evaluable_n = sum(!is.na(low_fullspan_alignment_flag)),
  high_boundary_softclip_n = sum(high_boundary_softclip_flag %in% TRUE, na.rm = TRUE),
  high_boundary_softclip_evaluable_n = sum(!is.na(high_boundary_softclip_flag)),
  high_multimap_n = sum(high_multimap_flag %in% TRUE, na.rm = TRUE),
  high_multimap_evaluable_n = sum(!is.na(high_multimap_flag)),
  high_lowmapq_n = sum(high_lowmapq_flag %in% TRUE, na.rm = TRUE),
  high_lowmapq_evaluable_n = sum(!is.na(high_lowmapq_flag))
), by = audit_group][order(match(audit_group, primary_groups))]

alignment_summary[, observed_in_both_cohorts_pct := safe_ratio(observed_in_both_cohorts_n, n_loci)]
alignment_summary[, low_core_coverage_pct := safe_ratio(low_core_coverage_n, low_core_coverage_evaluable_n)]
alignment_summary[, low_fullspan_library_pct := safe_ratio(low_fullspan_library_n, low_fullspan_library_evaluable_n)]
alignment_summary[, low_fullspan_alignment_pct := safe_ratio(low_fullspan_alignment_n, low_fullspan_alignment_evaluable_n)]
alignment_summary[, high_boundary_softclip_pct := safe_ratio(high_boundary_softclip_n, high_boundary_softclip_evaluable_n)]
alignment_summary[, high_multimap_pct := safe_ratio(high_multimap_n, high_multimap_evaluable_n)]
alignment_summary[, high_lowmapq_pct := safe_ratio(high_lowmapq_n, high_lowmapq_evaluable_n)]
write_tsv(alignment_summary, "A07_06_alignment_summary_by_group.tsv")

# 6. 573-LOCUS COMPACT AUDIT TABLE
target_a03 <- a03g[audit_group == "intergenic_true"]
target_aln <- aln[audit_group == "intergenic_true"]

keep_a03 <- c(
  "locus","support_class","N","Na","commonNa","PIC",
  "major_frequency","second_allele_count","second_allele_frequency",
  "highly_polymorphic_original","highly_polymorphic_and_common",
  "RNARNA_evaluable_instances","RNARNA_exact_supported_instances","RNARNA_exact_confirmation_rate",
  "WGS_evaluable_instances","WGS_exact_supported_instances","WGS_exact_confirmation_rate"
)
keep_aln <- c(
  "locus","observed_in_sunlab","observed_in_fudan","observed_in_both_cohorts",
  "total_libraries","n_window_observed_libraries","n_core_observed_libraries","n_fullspan_positive_libraries",
  "window_observed_library_fraction","core_observed_library_fraction",
  "fullspan_positive_library_fraction","fullspan_alignment_fraction_core",
  "boundary_softclip_alignment_fraction_window","nh_multimap_fraction_tagged","low_mapq_alignment_fraction_window",
  "core_coverage_pctile_vs_intron","fullspan_library_pctile_vs_intron","fullspan_alignment_pctile_vs_intron",
  "boundary_softclip_pctile_vs_intron","multimap_pctile_vs_intron","lowmapq_pctile_vs_intron",
  "low_core_coverage_flag","low_fullspan_library_flag","low_fullspan_alignment_flag",
  "high_boundary_softclip_flag","high_multimap_flag","high_lowmapq_flag"
)

need_cols(target_a03, keep_a03, "target A03")
need_cols(target_aln, keep_aln, "target alignment")

target <- merge(target_a03[, ..keep_a03], target_aln[, ..keep_aln], by = "locus", all = TRUE, sort = TRUE)

# A descriptive, non-clinical/non-causal evidence label. It deliberately avoids
# claiming transcript origin or excluding contamination.
common_flag <- grepl("^common-supported", target$support_class)
target[, A03_common_supported := common_flag]
target[, RNARNA_exact_supported_any := as_num(RNARNA_exact_supported_instances) > 0]
target[, WGS_exact_supported_any := as_num(WGS_exact_supported_instances) > 0]
target[, any_alignment_risk_flag := rowSums(cbind(
  low_core_coverage_flag %in% TRUE,
  low_fullspan_library_flag %in% TRUE,
  low_fullspan_alignment_flag %in% TRUE,
  high_boundary_softclip_flag %in% TRUE,
  high_multimap_flag %in% TRUE
), na.rm = TRUE) > 0]

target[, evidence_note := fifelse(
  A03_common_supported & (WGS_exact_supported_any | RNARNA_exact_supported_any) & !any_alignment_risk_flag,
  "well_supported_unannotated_candidate",
  fifelse((WGS_exact_supported_any | RNARNA_exact_supported_any) & !any_alignment_risk_flag,
          "genotype_supported_but_transcript_origin_uncertain",
  fifelse(any_alignment_risk_flag,
          "low_support_or_mapping_risk",
          "insufficient_evidence"))
)]

write_tsv(target, "A07_07_intergenic_true_573_locus_audit.tsv")

add_qc("target audit row count", nrow(target), EXPECTED_TRUE_INTERGENIC,
       nrow(target) == EXPECTED_TRUE_INTERGENIC && !anyDuplicated(target$locus),
       "One row per intergenic_true locus")

# 7. COMPACT DECISION SUMMARY
# Support-class headline from exact A03 labels.
target_support <- target[, .N, by = support_class][order(-N)]
target_support[, pct := 100 * N / sum(N)]
write_tsv(target_support, "A07_08_target_support_class_summary.tsv")

note_summary <- target[, .N, by = evidence_note][order(-N)]
note_summary[, pct := 100 * N / sum(N)]
write_tsv(note_summary, "A07_09_target_evidence_note_summary.tsv")

# 8. FINAL QC / STATUS
write_tsv(qc, "A07_00_RUN_QC.tsv")
critical_fail <- any(!qc$pass)
if (any(!qc$pass)) stop("Intergenic QC failed; check A07_00_RUN_QC.tsv")
