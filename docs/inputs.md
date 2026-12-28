# Study inputs

Paths in [inputs.tsv](inputs.tsv) are relative to `RNASTR_INPUT` (default `data/`). This is a downstream analysis of this cohort. It assumes the original chromosome names, locus identifiers, library conventions and filtering decisions. The upstream alignments, HipSTR and ExpansionHunter runs, VEP annotation and featureCounts quantification are described in the manuscript.

## Sample key

`VBsampleinfo.xlsx` is the original private analysis workbook. Each required sheet has a title row, then column names in row 2. Use consistent library IDs in the key and call files. Table S1 is the published inventory. Its presentation layout differs from the analysis workbook.

| Sheet | Key columns | Use |
| --- | --- | --- |
| `total` | `ID`, `individual`, `gender`, `seq` | Library to participant mapping, sex (`male` or `female`) and sequencing type (`RNA` for RNA libraries) |
| `unrelated_individuals` | `ID`, `individual` | One catalog library per participant, 167 participants including 84 males |
| `repeatability` | `individual`, `R1`, `R2` | 25 RNA technical-replicate pairs |
| `concordance` | `individual`, `RNA`, `DNA` | 65 RNA–WGS comparisons involving 50 individuals |

Participant keys and intermediate tables must stay in the controlled analysis environment. Some scripts infer the cohort from the library prefix and group technical replicates using the original naming convention.

## Genotypes and coordinates

The GRCh38 HipSTR reference file `GRCh38.hipstr_reference.refine.bed` is a headerless seven-column table. Its fields are chromosome, 1-based inclusive start, inclusive end, period, copy number, locus ID and motif. The study reference uses `X` and `Y`. Step 01 exports `pSTR_0based.bed` with a 0-based start, exclusive end and locus ID for the BAM helper. Check that contig names match the alignments.

RNA libraries and matched WGS were genotyped separately with HipSTR v0.6.2. The minimum read count per locus was 10. RNA retained duplicates (`--no-rmdup`). The study used diploid calls throughout, including male X and Y, with `--haploid-chrs` unset. Fully filtered calls used minimum quality 0.9, maximum flanking indel and stutter fractions of 0.15 each, and minimum allele and strand bias of −2 each.

- `1_expression/hipstr.filtered.rna.vcf.gz` contains filtered calls before the catalog screen. `1_expression/removedlocus_with_wrongallele.txt` lists excluded locus IDs in column 1.
- `pstr.rna.recode.vcf.gz` contains RNA calls for the selected pSTRs. `pstr.recode.vcf.gz` contains fully filtered RNA and WGS genotypes with a common allele index at each locus. The files use locus IDs in VCF column 3 and the original HipSTR genotype encoding.
- `pstr.ase.recode.vcf.gz` uses relaxed minimum allele bias. Step 05 requires GT, DP, PDP, AB and DAB. The fully filtered file supplies the DNA call mask. RNA–DNA comparisons use RNA DP ≥ 3 where specified in the manuscript. Step 10 applies BH correction to the imbalance tests before depth stratification.

The catalog requires an initial genotyping rate of at least 50%. For Y the original numerator counted available calls across 167 individuals and the denominator was 84 males. Step 01 also counts calls in males alone. One pSTR and two mSTRs fall below 50% on recount. `chromosome_flags.tsv` records these loci and the 545 X and 75 Y pSTRs outside the pseudoautosomal regions. These flags overlap. One of the 75 Y pSTRs also has a low male-only rate. Interpret diploid estimates for flagged loci with caution, particularly apparent male heterozygosity. No haploid recall is performed.

## Annotation and expression

- `2_annotation/pstr.rna.recode.annotated.vcf.gz` contains compressed VEP **tabular** output despite its filename. Step 02 reads columns 1, 5, 7 and 14. `annotation_order.xlsx` in the same directory maps consequences using `group`, `annotation`, `order`, `subgroup` and `suborder`.
- The two `7_eSTR/featurecounts_raw.*.txt` files contain the standard `Geneid` header and individual BAM count columns for 45 and 147 RNA libraries. Step 08 sums raw counts across technical replicates before normalization. Step 09 matches the expression, genotype and covariate identifiers before fitting the models.
- [reference/refseq_ensembl.tsv](../reference/refseq_ensembl.tsv) contains the 6,262 RefSeq-to-Ensembl assignments retained from the original analysis. Version suffixes are stripped for matching. The table keeps the set of tested intronic pairs reproducible across annotation updates. It contains public identifiers only.

## Alignment summaries

Steps 10, 13 and 14 use precomputed per-library or per-locus summaries. If these are available, use their paths in [inputs.tsv](inputs.tsv) and skip BAM extraction. To regenerate them, run the two helpers in Bash on Linux with Python 3, samtools, bcftools, bedtools and Rscript. Use the corresponding RNA alignments from the study. Each private BAM list can contain tab-separated `sample_id` and `absolute_bam_path` columns without a header. Review `bash tools/duplicates.sh --help` and `bash tools/alignment.sh --help` for options, scratch space and resume behavior.

For the following example use the default project directories, `data/sunlab.bams.tsv` for the 45-library batch and `data/fudan.bams.tsv` for the 147-library batch. Run step 01 first. Provide the matching relaxed-bias HipSTR call set and BAM list with consistent sample names. Check ID mappings before combining results.

```bash
set -e
for batch in sunlab fudan
do
  bash tools/duplicates.sh \
    --bam-list "data/$batch.bams.tsv" --prefix "$batch" \
    --vcf data/pstr.ase.recode.vcf.gz \
    --outdir data/FSIG0928/01duplication
  bash tools/alignment.sh \
    --bam-list "data/$batch.bams.tsv" --prefix "$batch.a04" \
    --bed results/01/pSTR_0based.bed --expected-loci 24013 \
    --outdir data/FSIG0928/04benchmark
done
```

The duplicate analysis estimates the effect of local duplicate burden on depth. The original genotypes remain unchanged. Alignment summaries describe features around the STRs and are evaluated against matched DNA calls.

## Table S10

Step 07 uses the ExpansionHunter VCFs, variant catalog, positions and threshold table in `6_disease/`. For Table S10, run this separate Python 3 helper after step 07. It uses only the Python standard library.

```sh
python3 tools/threshold_audit.py \
  --dna-vcf data/6_disease/disease.dna.vcf \
  --rna-vcf data/6_disease/disease.rna.vcf \
  --thresholds data/6_disease/disease_threshold.config.txt \
  --out results/07/threshold_audit.tsv
```

The input threshold table has a header, locus ID in column 1 and threshold in column 3. The two loci are ATXN8OS and TCF4. It lists WGS repeat-length estimates at or above the selected thresholds and records uncertainty intervals and read evidence. `RNA_target_record_retained` indicates whether the locus occurs in the RNA file at all. It does not indicate a matched RNA call for that participant.
