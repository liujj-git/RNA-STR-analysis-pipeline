# RNA-STR analysis pipeline

Analysis code for **Transcriptome-Wide Identification and Reliability Assessment of Polymorphic Short Tandem Repeats in Human Blood**.

The workflow starts with HipSTR call sets, variant annotations, expression counts, alignment summaries and ExpansionHunter calls. Sequencing data and participant-level files require authorized access. See the article's data availability statement and the [input guide](docs/inputs.md).

## Running the analysis

Use 64-bit R with Cairo graphics support. The scripts were checked with R 4.3.3. Install the [required R packages](docs/packages.tsv) from CRAN and `edgeR` from Bioconductor. Keep the archived [RefSeq–Ensembl mapping](reference/refseq_ensembl.tsv) in the repository.

From the repository root, place the [study inputs](docs/inputs.tsv) in `data/` following the listed paths. Use `RNASTR_INPUT` and `RNASTR_OUTPUT` to specify other input and output directories. Results default to `results/`, grouped by step. Keep all participant-level files private.

```sh
Rscript run.R list       # List the analyses
Rscript run.R check      # Check external inputs, packages and R syntax
Rscript run.R all        # Run the workflow in order
```

For a single branch, supply step numbers in [dependency order](docs/scripts.tsv). For example, `Rscript run.R 02 08 09` runs annotation, expression preparation and eSTR mapping. Use a fresh output directory when changing datasets.

## Analyses and outputs

| Step | Analysis | Figures and tables |
| --- | --- | --- |
| [01](scripts/01_catalog.R) | Catalog, read depth and sex-chromosome flags | Fig. 2, S2–S5 · Tables S3, S4 |
| [02](scripts/02_annotation.R) | VEP consequences and intergenic categories | Fig. S6 |
| [03](scripts/03_composition.R) | Genomic distribution and repeat motifs | Fig. 3, S7–S9 · Table S5 |
| [04](scripts/04_concordance.R) | Genotype concordance and sequence differences | Fig. 4, S10, S11, S13, S14 |
| [05](scripts/05_allelic.R) | Allelic dropout and read imbalance | Fig. 5, S15 |
| [06](scripts/06_diversity.R) | Allele frequencies and forensic parameters | Fig. 6, S16 · Tables S7, S8 |
| [07](scripts/07_disease.R) | Disease-associated STRs | Figs. S17, S18 · Table S10 |
| [08](scripts/08_expression.R) | Gene expression and technical replicates | Inputs for step 09 |
| [09](scripts/09_estr.R) | Intronic eSTR associations and batch sensitivity | Fig. S1 · Table S11 |
| [10](scripts/10_depth.R) | Duplicate burden, read depth and imbalance reproducibility | Section 3.4 |
| [11](scripts/11_replicates.R) | Replicate concordance by depth and reference deviation | Section 3.3 |
| [12](scripts/12_support.R) | Allele counts and confirmation in replicates and WGS | Section 3.5 · Table S3 |
| [13](scripts/13_alignment.R) | Individual-balanced concordance by alignment feature | Fig. S12 · Table S6 |
| [14](scripts/14_intergenic.R) | Evidence for loci without nearby transcript annotation | Table S3 |
| [15](scripts/15_supplementary.R) | Tabular exports | Tables S3, S5, S7 and S11 |

The catalog retains 24,013 pSTRs. Step 01 flags pSTRs outside the pseudoautosomal regions on X and Y and records the male-only Y recount. Interpret the corresponding statistics in Table S7 with caution. Details are in [Genotypes and coordinates](docs/inputs.md#genotypes-and-coordinates).

The [alignment helpers](docs/inputs.md#alignment-summaries) regenerate summary inputs from BAMs when needed. The [Table S10 helper](docs/inputs.md#table-s10) extracts the repeat-length estimates, confidence intervals and read support for the two reported loci.

Fig. 1 is a workflow schematic. Tables S1 and S2 describe the study inputs. Table S9 includes independent capillary electrophoresis measurements. Step 15 exports analysis fields as TSV files. The formatted supplementary workbook is maintained separately.

## License

The [MIT License](LICENSE) covers the code. It grants no rights to participant data.
