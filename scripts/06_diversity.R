# Sequence-aware allele counts and diversity | Fig. 6, Fig. S16 and Tables S7-S8
# Run from the repository root with Rscript run.R 06.

library(tidyr)
library(vcfR)
library(data.table)
library(dplyr)
library(readxl)
library(ggplot2)

base_theme <- theme_bw() +
  theme(axis.title   = element_text(face = "bold", colour = "black", size = 15),
        axis.title.x = element_text(face = "bold", colour = "black", size = 12),
        axis.title.y = element_text(face = "bold", colour = "black", size = 12),
        axis.text.x  = element_text(face = "bold", colour = "black", size = 10),
        axis.text.y  = element_text(face = "bold", colour = "black", size = 10))

# Allele sequence ladder + copy-number genotype table
raw_vcf <- read.vcfR(input("pstr.rna.recode.vcf.gz"))
config  <- read.table(input("GRCh38.hipstr_reference.refine.bed"))

allele_ladder <- data.frame("locus" = raw_vcf@fix[, 3],
                            "Ref" = raw_vcf@fix[, 4],
                            "Alt" = raw_vcf@fix[, 5])
allele_ladder <- na.omit(gather(allele_ladder, key = "allele_group", value = "sequence", -locus))
temp1 <- allele_ladder[!grepl(",", allele_ladder$sequence), ]
temp2 <- allele_ladder[grepl(",", allele_ladder$sequence), ]
temp3 <- do.call(rbind, apply(temp2, 1, function(x) {
  alt_allele <- unlist(strsplit(x[3], ","))
  data.frame("locus" = x[1], "allele_group" = 1:length(alt_allele), "sequence" = alt_allele, row.names = NULL)
}))
temp3 <- temp3[nchar(temp3$sequence) != 0, ]   # individual malformed alt (Human_STR_904666)
temp1 <- rbind(temp1, temp3)
temp1$allele_group[temp1$allele_group == "Ref"] <- 0
temp1$allele_group[temp1$allele_group == "Alt"] <- 1
temp1$period_size <- as.numeric(config[match(temp1$locus, config[, 6]), 4])
temp2 <- nchar(temp1[, 3]) %/% temp1[, 4]
temp3 <- nchar(temp1[, 3]) %% temp1[, 4]
temp3[temp3 != 0] <- paste(".", temp3[temp3 != 0], sep = "")
temp3[temp3 == 0] <- ""
temp1$ncopy <- paste(temp2, temp3, sep = "")
temp1$ncopy_label <- paste(temp1$locus, temp1$ncopy, sep = "@")
temp2 <- as.data.frame(table(temp1$ncopy_label))
temp2[, 1] <- as.character(temp2[, 1])
temp2 <- temp2[temp2$Freq != 1, 1]                       # same-length, different-sequence alleles
setDT(temp1)
temp1[!temp1$ncopy_label %in% temp2, ncopy_label := ncopy]
temp1[temp1$ncopy_label %in% temp2, ncopy_label := { paste(ncopy, seq_along(ncopy), sep = "_") }, by = ncopy_label]
temp1$unique_label <- paste(temp1$locus, temp1$allele_group, sep = "@")
allele_ladder <- temp1

# GT table (allele-index) -> copy-number labels
gt_df <- as.data.frame(extract.gt(raw_vcf, element = "GT"))
gt_df <- data.frame("locus" = rownames(gt_df), gt_df)
gt_df <- na.omit(gather(gt_df, key = "sample", value = "GT", -locus))
gt_df <- separate(gt_df, col = "GT", into = c("allele1", "allele2"), sep = "\\|")
gt_df[as.numeric(gt_df$allele1) > as.numeric(gt_df$allele2), c("allele1", "allele2")] <-
  gt_df[as.numeric(gt_df$allele1) > as.numeric(gt_df$allele2), c("allele2", "allele1")]   # keep lower index first
gt_df$A1_label <- paste(gt_df$locus, gt_df$allele1, sep = "@")
gt_df$A2_label <- paste(gt_df$locus, gt_df$allele2, sep = "@")
gt_df$ncopy1 <- unlist(allele_ladder[match(gt_df$A1_label, allele_ladder$unique_label), "ncopy_label"])
gt_df$ncopy2 <- unlist(allele_ladder[match(gt_df$A2_label, allele_ladder$unique_label), "ncopy_label"])
gt_df <- gt_df[, c("locus", "sample", "ncopy1", "ncopy2")]
colnames(gt_df) <- c("locus", "sample", "allele1", "allele2")
gt_df <- unite(gt_df, "GT", c("allele1", "allele2"), sep = ",")
gt_df <- spread(gt_df, key = "sample", value = "GT")

allele_ladder <- allele_ladder[, c("locus", "period_size", "allele_group", "sequence", "ncopy", "ncopy_label")]
allele_ladder <- allele_ladder[order(allele_ladder$locus), ]
write.table(allele_ladder, "allele_sequence.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
write.table(allele_ladder[!grepl("STR", allele_ladder$locus), ],
            "allele_sequence.reported.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
write.table(gt_df, "GT.copynumber.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
rm(raw_vcf)

# Forensic-parameter functions  (math kept verbatim)
identify_het <- function(x) {
  allele <- unlist(strsplit(x[1], ","))
  if (length(unique(allele)) == 1) "Homo" else "Het"
}
MPvalue <- function(freq = "") {
  if (length(freq) == 1) return(0)
  Frequency <- c()
  for (i in 1:length(freq)) {
    Frequency <- c(Frequency, freq[i] * freq[i])
    for (j in (1 + i):length(freq)) {
      if (j > length(freq)) break
      Frequency <- c(Frequency, 2 * freq[i] * freq[j])
    }
  }
  sum(Frequency * Frequency)
}
DP_value <- function(x) {
  if (length(x) == 1) return(0)
  p1 <- 0; p2 <- 0
  for (i in seq_along(x)) { p1 <- p1 + (x[i])^2; p2 <- p2 + (x[i])^4 }
  1 - 2 * p1^2 + p2
}
PE2_value <- function(x) {
  if (length(x) == 1) return(0)
  p1 <- 0; p2 <- 0
  for (i in seq_along(x)) {
    p1 <- p1 + ((x[i])^2) * ((1 - x[i])^2)
    if (i != length(x)) for (j in (i + 1):length(x)) p2 <- p2 + 2 * x[i] * x[j] * ((1 - x[i] - x[j])^2)
  }
  p1 + p2
}
PE3_value <- function(x) {
  if (length(x) == 1) return(0)
  p1 <- 0; p2 <- 0
  for (i in seq_along(x)) {
    p1 <- p1 + x[i] * ((1 - x[i])^2)
    if (i != length(x)) for (j in (i + 1):length(x)) p2 <- p2 + 0.5 * (x[i]^2) * (x[j]^2) * (4 - 3 * x[i] - 3 * x[j])
  }
  p1 - p2
}
PIC_value <- function(x) {
  if (length(x) == 1) return(0)
  p1 <- 0; p2 <- 0
  for (i in seq_along(x)) { p1 <- p1 + (x[i])^2; p2 <- p2 + (x[i])^4 }
  1 - p1 - p1^2 + p2
}
Ae_value <- function(x) {
  if (length(x) == 1) return(0)
  p1 <- 0
  for (i in seq_along(x)) p1 <- p1 + (x[i])^2
  1 / p1
}

forensic_parameters_calculator <- function(x) {
  locus <- x[1]
  GT <- na.omit(x[-1])
  if (length(GT) == 0)
    return(data.frame(locus = locus, N = 0L, Na = 0L, commonNa = 0L,
                      Ho = NA_real_, He = NA_real_, MP = NA_real_, DP = NA_real_,
                      PE2 = NA_real_, PE3 = NA_real_, PIC = NA_real_, Ae = NA_real_, row.names = NULL))
  alleles <- unlist(strsplit(GT, ","))
  allele_number <- length(alleles)                       # N (allele observations)
  allele_type   <- length(unique(alleles))               # Na
  allele_table  <- as.data.frame(table(alleles))
  allele_freq   <- allele_table[, 2] / sum(allele_table[, 2])
  common_allele_type <- length(allele_freq[allele_freq > 0.01])
  GT_table  <- as.data.frame(table(GT))
  Het_grepl <- apply(GT_table, 1, identify_het)
  Observe_Het <- round(sum(GT_table[which(Het_grepl == "Het"), 2]) / sum(GT_table[, 2]), 4)
  Expect_Het  <- round(allele_number / (allele_number - 1) * (1 - sum((allele_table[, 2] / sum(allele_table[, 2]))^2)), 4)
  data.frame(locus = locus, N = allele_number, Na = allele_type, commonNa = common_allele_type,
             Ho = Observe_Het, He = Expect_Het,
             MP = round(MPvalue(allele_freq), 4), DP = round(DP_value(allele_freq), 4),
             PE2 = round(PE2_value(allele_freq), 4), PE3 = round(PE3_value(allele_freq), 4),
             PIC = round(PIC_value(allele_freq), 4), Ae = round(Ae_value(allele_freq), 4), row.names = NULL)
}
allele_freq_calculator <- function(x) {
  locus <- x[1]
  GT <- na.omit(x[-1])
  if (length(GT) == 0) return(NULL)                      # no alleles to report
  alleles <- unlist(strsplit(GT, ","))
  allele_table <- as.data.frame(table(alleles))
  data.frame(locus = locus, allele = as.character(allele_table[, 1]),
             frequency = round(allele_table[, 2] / sum(allele_table[, 2]), 3), row.names = NULL)
}

# Per-locus forensic parameters + allele frequencies (unrelated individuals)
unrelated_individuals <- read_excel(input("VBsampleinfo.xlsx"), sheet = "unrelated_individuals")
colnames(unrelated_individuals) <- unrelated_individuals[1, ]
unrelated_individuals <- unrelated_individuals[-1, ]
individual_gt <- gt_df[, colnames(gt_df) %in% c("locus", unrelated_individuals$ID)]

fp_df <- do.call(rbind, apply(individual_gt, 1, forensic_parameters_calculator))
write.table(fp_df, "forensic_parameters.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
allele_freq_df <- do.call(rbind, apply(individual_gt, 1, allele_freq_calculator))
write.table(allele_freq_df, "allele_freq.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# reported (named marker) loci
pSTR_group <- read.table(prior("02", "STR_annotation_group.txt"), header = TRUE, sep = "\t", quote = "", stringsAsFactors = FALSE)
reported_locus <- allele_freq_df[!grepl("Human", allele_freq_df$locus), ]
reported_locus$sequence <- allele_ladder$sequence[match(paste(reported_locus$locus, reported_locus$allele, sep = "@"),
                                                        paste(allele_ladder$locus, allele_ladder$ncopy_label, sep = "@"))]
reported_locus$group <- pSTR_group$final_group[match(reported_locus$locus, pSTR_group$locus)]
reported_locus <- reported_locus[, c("locus", "group", "allele", "sequence", "frequency")]
write.table(reported_locus, "reported_locus.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
write.table(fp_df[fp_df$locus %in% reported_locus$locus, ], "forensic_parameters.reported_locus.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# Na, commonNa, PIC by region x motif
polymorphism_region <- pSTR_group[, c("locus", "final_group")]
colnames(polymorphism_region)[2] <- "group"
polymorphism_region$period_size <- config[match(polymorphism_region$locus, config[, 6]), 4]
polymorphism_region$Na       <- fp_df$Na[match(polymorphism_region$locus, fp_df$locus)]
polymorphism_region$commonNa <- fp_df$commonNa[match(polymorphism_region$locus, fp_df$locus)]
polymorphism_region$PIC      <- fp_df$PIC[match(polymorphism_region$locus, fp_df$locus)]
polymorphism_region$group <- factor(polymorphism_region$group, levels = c("CDS", "5_UTR", "3_UTR", "intron", "intergenic"))
polymorphism_region$period_size <- factor(polymorphism_region$period_size, levels = 2:6, labels = c("Di", "Tri", "Tetra", "Penta", "Hexa"))
polymorphism_region <- na.omit(polymorphism_region)

# Major allele frequency + copy-number difference analyses
# Sum frequencies for sequence variants of the same repeat length.
# Resolve ties by first appearance within the locus, as in the frequency table.
lengths_dt <- data.table(locus = allele_freq_df$locus,
                         Ncopy = as.numeric(sub("_.*$", "", allele_freq_df$allele)),
                         frequency = allele_freq_df$frequency)
major_dt <- lengths_dt[, .(freq = sum(frequency), first_row = .I[1L]), by = .(locus, Ncopy)]
major_dt[, locus_order := match(locus, unique(locus))]
setorder(major_dt, locus_order, -freq, first_row)
major_dt[, group := ifelse(duplicated(locus), "alt_allele", "major_allele")]
major_dt[, ncopy_dif := Ncopy - Ncopy[1L], by = locus]
major_allele_df <- as.data.frame(major_dt[, .(locus, Ncopy, freq, group, ncopy_dif)])
major_allele_df$freq[major_allele_df$freq > 1] <- 1

# Counts are UNWEIGHTED distinct alt alleles (one per locus x alt-Ncopy). This matches
# weighting (round(freq*N)) gives a different split and zeroes out rare alleles. See
temp1 <- major_allele_df[major_allele_df$ncopy_dif %% 1 == 0 & major_allele_df$ncopy_dif <= 10 &
                           major_allele_df$ncopy_dif >= -10 & major_allele_df$group == "alt_allele", ]
temp2 <- data.frame()
for (i in unique(temp1$ncopy_dif))
  temp2 <- rbind(temp2, data.frame("ncopy_dif" = i, "counts" = nrow(temp1[temp1$ncopy_dif == i, ])))
temp2$percentage <- temp2$counts / sum(temp2$counts)
temp2$group[temp2$ncopy_dif > 0] <- "positive"
temp2$group[temp2$ncopy_dif < 0] <- "negative"
temp2$ncopy_dif <- factor(temp2$ncopy_dif, levels = c(seq(-10, -1, 1), seq(1, 10, 1)),
                          labels = as.character(c(seq(-10, -1, 1), seq(1, 10, 1))))

mar <- major_allele_df[major_allele_df$group == "major_allele", ]
mar$N <- fp_df[match(mar$locus, fp_df$locus), "N"]
mar$reference_length <- config[match(mar$locus, config[, 6]), 3] - config[match(mar$locus, config[, 6]), 2] + 1
mar$period_size <- config[match(mar$locus, config[, 6]), 4]
mar$reference_ncopy <- as.numeric(paste(mar$reference_length %/% mar$period_size, mar$reference_length %% mar$period_size, sep = "."))
mar$ncopy_dif <- mar$Ncopy - mar$reference_ncopy
mar <- mar[mar$ncopy_dif >= -10 & mar$ncopy_dif <= 10 & mar$ncopy_dif %% 1 == 0, ]
mar$PIC <- fp_df[match(mar$locus, fp_df$locus), "PIC"]
temp2 <- data.frame()
for (i in unique(mar$ncopy_dif))
  temp2 <- rbind(temp2, data.frame("ncopy_dif" = i, "counts" = nrow(mar[mar$ncopy_dif == i, ])))
temp2$percentage <- temp2$counts / sum(temp2$counts)
temp2$group[temp2$ncopy_dif == 0] <- "identical"
temp2$group[temp2$ncopy_dif > 0]  <- "positive"
temp2$group[temp2$ncopy_dif < 0]  <- "negative"
temp2$ncopy_dif <- factor(temp2$ncopy_dif, levels = seq(-10, 10, 1), labels = as.character(seq(-10, 10, 1)))

poly <- fp_df[!is.na(fp_df$PIC) & fp_df$Na >= 2, ]      # polymorphic loci (Na >= 2)
num_cols <- c("Na", "commonNa", "Ho", "He", "MP", "DP", "PE2", "PE3", "PIC", "Ae")

summ <- do.call(rbind, lapply(num_cols, function(cn) {
  v <- as.numeric(poly[[cn]])
  data.frame(parameter = cn, mean = round(mean(v, na.rm = TRUE), 4), median = round(median(v, na.rm = TRUE), 4),
             min = round(min(v, na.rm = TRUE), 4), max = round(max(v, na.rm = TRUE), 4))
}))
write.table(summ, "forensic_summary.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# cumulative panel power for the reported (named marker) loci
rep_fp <- fp_df[fp_df$locus %in% reported_locus$locus & !is.na(fp_df$MP), ]
comb_PM  <- prod(rep_fp$MP)
comb_PD  <- 1 - comb_PM
comb_PE2 <- 1 - prod(1 - rep_fp$PE2)
comb_PE3 <- 1 - prod(1 - rep_fp$PE3)

mar_cc  <- mar[!is.na(mar$PIC) & !is.na(mar$Ncopy) & !is.na(mar$reference_ncopy), ]
ct_major <- suppressWarnings(cor.test(mar_cc$Ncopy, mar_cc$PIC))
ct_ref   <- suppressWarnings(cor.test(mar_cc$reference_ncopy, mar_cc$PIC))
ref_dist <- as.data.frame(table(factor(sign(mar$ncopy_dif), levels = c(-1, 0, 1),
                                       labels = c("shorter", "equal", "longer"))))
ref_dist$pct <- 100 * ref_dist$Freq / sum(ref_dist$Freq)

maj_all      <- major_allele_df[major_allele_df$group == "major_allele", ]   # one row per locus
n_loci_total <- nrow(maj_all)                                                # 24,013
maj_ge05     <- sum(maj_all$freq >= 0.5)
maj_lt05     <- sum(maj_all$freq <  0.5)                                      # the TRUE "<0.5" count
n_filter_dropped <- n_loci_total - nrow(mar)                                 # 24013-23827 (= the real "186")
n_equal_all  <- sum(mar$ncopy_dif == 0)                                       # major == reference
pct_equal_all <- 100 * n_equal_all / n_loci_total                            # over ALL pSTR (95.76%)

alt <- major_allele_df[major_allele_df$group == "alt_allele" &
                         major_allele_df$ncopy_dif %% 1 == 0 & abs(major_allele_df$ncopy_dif) <= 10, ]
alt$eN <- round(alt$freq * as.numeric(fp_df$N[match(alt$locus, fp_df$locus)]))
tot_eN <- sum(alt$eN)
pct_minor_single  <- 100 * sum(alt$eN[abs(alt$ncopy_dif) == 1]) / tot_eN
pct_minor_shorter <- 100 * sum(alt$eN[alt$ncopy_dif < 0]) / tot_eN
pct_minor_longer  <- 100 * sum(alt$eN[alt$ncopy_dif > 0]) / tot_eN
#   unweighted = each distinct alt allele counts once (keeps rare alleles that
#   round(freq*N) would zero out); freq_weighted = summed allele frequency.
n_alt        <- nrow(alt)
us_single    <- 100 * sum(abs(alt$ncopy_dif) == 1) / n_alt
us_shorter   <- 100 * sum(alt$ncopy_dif < 0) / n_alt
us_longer    <- 100 * sum(alt$ncopy_dif > 0) / n_alt
fw           <- sum(alt$freq)
fw_single    <- 100 * sum(alt$freq[abs(alt$ncopy_dif) == 1]) / fw
fw_shorter   <- 100 * sum(alt$freq[alt$ncopy_dif < 0]) / fw
fw_longer    <- 100 * sum(alt$freq[alt$ncopy_dif > 0]) / fw

na_v <- as.numeric(fp_df$Na)
n_multi <- sum(na_v >  2, na.rm = TRUE)                                       # Table S7: Na > 2
n_bi    <- sum(na_v == 2, na.rm = TRUE)                                       # Table S7: Na == 2
n_common_poly <- sum(as.numeric(fp_df$commonNa) >= 2, na.rm = TRUE)           # common-allele polymorphic

hp <- fp_df[na_v >= 3 & as.numeric(fp_df$PIC) >= 0.5, ]                       # highly polymorphic
hp <- hp[!is.na(hp$locus), ]
hp_motif <- table(factor(config[match(hp$locus, config[, 6]), 4], levels = 2:6,
                         labels = c("Di", "Tri", "Tetra", "Penta", "Hexa")))

pr <- polymorphism_region
pr$PIC <- as.numeric(pr$PIC); pr$Na <- as.numeric(pr$Na)
region_pic <- aggregate(PIC ~ group,       pr, function(x) mean(x, na.rm = TRUE))
na_motif   <- aggregate(Na  ~ period_size, pr, function(x) mean(x, na.rm = TRUE))

mar$region <- pSTR_group$final_group[match(mar$locus, pSTR_group$locus)]
mi <- mar[!is.na(mar$PIC) & mar$region == "intron", ]
ct_maj_in <- suppressWarnings(cor.test(as.numeric(mi$Ncopy),          as.numeric(mi$PIC)))
ct_ref_in <- suppressWarnings(cor.test(as.numeric(mi$reference_ncopy), as.numeric(mi$PIC)))

library(ggplot2); library(patchwork)

theme_jgg <- theme_classic(base_family = "Arial", base_size = 9) +
  theme(axis.title = element_text(colour = "black", size = 9),
        axis.text  = element_text(colour = "black", size = 8),
        axis.line  = element_line(colour = "black", linewidth = 0.4),
        axis.ticks = element_line(colour = "black", linewidth = 0.4),
        strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text = element_text(colour = "black", size = 8, margin = margin(2, 2, 2, 2)),
        legend.title = element_text(size = 8), legend.text = element_text(size = 7),
        legend.key.size = unit(3, "mm"),
        plot.tag = element_text(face = "bold", size = 11))
r_lab <- paste0("italic(r) == ", formatC(ct_major$estimate, format = "f", digits = 2))
pS14 <- ggplot(mar, aes(Ncopy, PIC)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#2D6DB1", fill = "#A6BDDB") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.15, vjust = 1.6,
           label = r_lab, parse = TRUE, size = 3) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.12, vjust = 3.3,
           label = "italic(P) < 0.001", parse = TRUE, size = 3) +
  scale_y_continuous(limits = c(0, NA)) +
  theme_jgg +
  labs(x = "Copy number of major allele", y = "PIC")
ggsave("FigS16.pdf", pS14, width = 6, height = 4, device = cairo_pdf)

# Locus counts in the two frequency groups reported in Section 3.5.
major_counts <- data.frame(
  major_allele_frequency = c("<0.5", ">=0.5"),
  loci = c(maj_lt05, maj_ge05))
stopifnot(sum(major_counts$loci) == n_loci_total)
major_counts$percent <- 100 * major_counts$loci / n_loci_total
write.table(major_counts, "major_frequency_summary.tsv", sep="\t", quote=FALSE, row.names=FALSE)

# Fig. 6
local({
  library(ggplot2)
  library(patchwork)
  figdir <- "."
  readtab <- function(sub) read.delim(sub,quote="",check.names=FALSE,stringsAsFactors=FALSE)
  alleles <- readtab("allele_freq.txt")
  meta <- readtab(prior("01", "locus_list.txt"))
  fp <- readtab("forensic_parameters.txt")
  ann <- readtab(prior("02", "STR_annotation_group.txt"))
  # Sum frequencies across sequence variants of the same repeat number,
  key <- sub("_.*$", "", alleles$allele)
  combo <- paste(alleles$locus,key,sep="@")
  first <- !duplicated(combo)
  freq <- as.numeric(rowsum(alleles$frequency,group=combo,reorder=FALSE))
  dd <- data.frame(locus=alleles$locus[first],Ncopy=as.numeric(key[first]),freq=freq)
  dd <- dd[order(match(dd$locus,unique(dd$locus)),-dd$freq,method="radix"),]
  lead <- !duplicated(dd$locus)
  majorcopy <- dd$Ncopy[lead][match(dd$locus,dd$locus[lead])]
  dd$ncopy_dif <- dd$Ncopy-majorcopy
  dd$group <- ifelse(lead,"major_allele","alt_allele")
  dd$freq <- pmin(dd$freq,1)
  major_allele_df <- dd
  pr <- ann[,c("locus","final_group")]
  names(pr)[2] <- "group"
  pr$period_size <- factor(meta$period_size[match(pr$locus,meta$locus)],levels=2:6,labels=c("Di","Tri","Tetra","Penta","Hexa"))
  pr$group <- factor(pr$group,levels=c("CDS","5_UTR","3_UTR","intron","intergenic"))
  pr$Na <- fp$Na[match(pr$locus,fp$locus)]
  pr$PIC <- fp$PIC[match(pr$locus,fp$locus)]
  polymorphism_region <- pr
  stopifnot(!anyDuplicated(pr$locus), setequal(dd$locus,pr$locus),
            all(complete.cases(pr)), all(is.finite(dd$freq)))
  theme_jgg <- theme_classic(base_family = "Arial", base_size = 9) +
    theme(axis.title = element_text(colour = "black", size = 9),
          axis.text  = element_text(colour = "black", size = 8),
          axis.line  = element_line(colour = "black", linewidth = 0.4),
          axis.ticks = element_line(colour = "black", linewidth = 0.4),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text = element_text(colour = "black", size = 8, margin = margin(2, 2, 2, 2)),
          legend.title = element_text(size = 8), legend.text = element_text(size = 7),
          legend.key.size = unit(3, "mm"),
          plot.tag = element_text(face = "bold", size = 11))
  motif_cols  <- c(Di = "#2D6DB1", Tri = "#E69F00", Tetra = "#2E933C",
                   Penta = "#56B4E9", Hexa = "#B279A7")
  region_labs <- c(CDS = "CDS", "5_UTR" = "5\u2032 UTR", "3_UTR" = "3\u2032 UTR",
                   intron = "intron", intergenic = "intergenic")
  maj <- major_allele_df[major_allele_df$group == "major_allele", ]
  alt <- major_allele_df[major_allele_df$group == "alt_allele", ]
  alt_i <- alt[alt$ncopy_dif %% 1 == 0 & abs(alt$ncopy_dif) <= 10, ]   # integer diffs, +/-10
  # A  major-allele frequency distribution (log-scaled count)
  # Keep the original cut points, close the last bin at 1 and omit empty bins on the log scale.
  edges <- c(0, (seq(0,18) + .5)/19, 1)
  n <- as.integer(table(cut(maj$freq, edges, right=TRUE, include.lowest=TRUE)))
  bins <- data.frame(lo=head(edges,-1),hi=tail(edges,-1),n=n)

  stopifnot(sum(n) == nrow(maj), length(n) == length(edges) - 1L)
  write.table(bins,file.path(figdir,"Fig6A_counts.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  pA <- ggplot(subset(bins,n>0), aes(xmin=lo,xmax=hi,ymin=0.5,ymax=n)) +
    geom_rect(fill="#2D6DB1",colour="black",linewidth=0.2) +
    scale_y_log10(breaks=10^(0:4), labels=c("1","10","100","1000","10000")) +
    scale_x_continuous(limits=c(0,1)) +
    theme_jgg + labs(x="Major-allele frequency", y="Loci (log scale)")

  # B  step-size of minor (alt) alleles relative to the major allele (central range)
  stepDF <- as.data.frame(table(dif = alt_i$ncopy_dif[abs(alt_i$ncopy_dif) <= 6]))
  stepDF$dif <- as.integer(as.character(stepDF$dif))
  stepDF$pct <- 100 * stepDF$Freq / nrow(alt_i)        # % of all minor alleles
  pB <- ggplot(stepDF, aes(factor(dif), pct)) +
    geom_col(fill = "#2D6DB1", colour = "black", linewidth = 0.2, width = 0.85) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    theme_jgg +
    labs(x = "Minor-allele size minus major (repeat units)", y = "% of minor alleles")

  # C  Na by region x motif (full width, no text annotations)
  pC <- ggplot(polymorphism_region, aes(group, Na, fill = period_size)) +
    geom_boxplot(position = position_dodge(0.8), outlier.size = 0.2,
                 linewidth = 0.3, colour = "black") +
    scale_fill_manual(values = motif_cols, name = "Motif") +
    scale_x_discrete(labels = region_labs) +
    coord_cartesian(ylim = c(2, 12)) +     # trim extreme outliers for readability
    theme_jgg + labs(x = NULL, y = "Number of alleles (Na)")

  # D  PIC by region x motif (full width)
  pD <- ggplot(polymorphism_region, aes(group, PIC, fill = period_size)) +
    geom_boxplot(position = position_dodge(0.8), outlier.size = 0.2,
                 linewidth = 0.3, colour = "black") +
    scale_fill_manual(values = motif_cols, name = "Motif") +
    scale_x_discrete(labels = region_labs) +
    scale_y_continuous(expand = expansion(mult = c(0.01, 0.03))) +
    theme_jgg + labs(x = "Region", y = "PIC")

  # ---- assemble: A|B on top, C and D each full width; collect the motif legend ----
  fig4 <- (pA | pB) / pC / pD +
    plot_layout(heights = c(0.9, 1, 1), guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 11), legend.position = "right")
  ggsave(file.path(figdir,"Fig6.pdf"),fig4,width=11,height=11,device=cairo_pdf)
  write.table(stepDF,file.path(figdir,"Fig6B_counts.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
})
