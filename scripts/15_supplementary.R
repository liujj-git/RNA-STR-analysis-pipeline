# Supplementary tables | Tables S3, S5, S7 and S11
# Run from the repository root with Rscript run.R 15.

library(data.table)
tsv <- function(p) fread(p, sep="\t", na.strings="NA", quote="", check.names=FALSE)
save_tab <- function(x, p) fwrite(x,p,sep="\t",quote=FALSE,na="NA")
catalog <- tsv(prior("01","locus_list.txt"))
flags <- tsv(prior("01","chromosome_flags.tsv"))
support <- tsv(prior("12","A03_results/A03_02_catalog_locus_support.tsv"))
notes <- tsv(prior("14","A07_intergenic_light_audit/A07_07_intergenic_true_573_locus_audit.tsv"))
fp <- tsv(prior("06","forensic_parameters.txt"))
motifs <- tsv(prior("03","motif_df.txt"))
assoc <- tsv(prior("09","eSTRs_catalog.tsv"))

# Match by locus rather than row position. Preserve the discovery ordering.
p_ids <- catalog[group=="polymorphic", locus]
stopifnot(all(vapply(list(catalog,flags,support,notes,fp,motifs),function(x)
          !anyNA(x$locus) && !anyDuplicated(x$locus),logical(1))),
          setequal(flags$locus,catalog$locus),setequal(support$locus,p_ids),
          all(p_ids %in% fp$locus),all(notes$locus %in% p_ids),all(motifs$locus %in% p_ids))
classes <- c("common-supported (>1%)" = "\u22652 alleles each at frequency >1%",
             "singleton-supported" = "second allele observed once",
             "doubleton-supported" = "second allele observed twice",
             ">=3-count rare-supported" = "second allele observed \u22653 times and frequency \u22641%")
stopifnot(all(support$support_class %in% names(classes)))
s3 <- copy(catalog)
s3[, period_size := c("Di","Tri","Tetra","Penta","Hexa")[as.integer(period_size)-1L]]
stopifnot(!anyNA(s3$period_size))
setnames(s3,"period_size","motif_length")
ix <- match(s3$locus,support$locus)
s3[, second := support$second_allele_count[ix]]
s3[, afgroup := unname(classes[support$support_class[ix]])]
s3[, high := as.integer(support$highly_polymorphic_and_common[ix])]
s3[, note := notes$evidence_note[match(locus,notes$locus)]]
s3[, flag := flags$sex_chromosome_flag[match(locus,flags$locus)]]
setnames(s3,c("second","afgroup","high","note","flag"),
         c("counts of second allele","allele-count group",
           "highly polymorphic and \u22652 alleles >1%","confidence note of source","Sex chromosome flag"))
save_tab(s3,"Table_S3.tsv")
save_tab(motifs[,.(locus,feature,motif,pattern)],"Table_S5.tsv")
save_tab(fp[locus %in% p_ids,.(locus,N,Na,Ho,He,PIC,Ae)],"Table_S7.tsv")
save_tab(assoc[fdr < 0.10][order(fdr,p)],"Table_S11_hits.tsv")
writeLines(c(
  "S3: Non-PAR pSTRs lie outside the pseudoautosomal regions of X and Y. Male calls used a diploid model.",
  "S5: The motif pattern analysis includes only entries with one motif listed in the HipSTR reference.",
  "S7: N counts observed allele copies. Interpret flagged X/Y loci with caution, especially apparent male heterozygosity.",
  "S11: The primary threshold is BH-adjusted P < 0.05. The extended list uses BH-adjusted P < 0.10."
), "table_notes.txt")
