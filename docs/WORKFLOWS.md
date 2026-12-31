# Workflows & Statistical Methods

## Format detection

`app/core/ingest.py` inspects the first lines of each file (plain or gzip) and computes a SHA-256 digest:
- `@header / + / seq / qual` → `fastq`
- `>header` → `fasta`
- `##fileformat=VCF` or `#CHROM ... POS` → `vcf`
- GFF/GTF/BED/SAM signatures → respective kinds
- Delimited tables with ≥2 numeric sample columns → `numeric_matrix`; otherwise `table`

Header vocabulary (`gene`, `transcript`, `count`, `AO`, `ASV`, `OTU`, `phylum`, `genus`, `16S`) helps distinguish RNA-seq count matrices from amplicon abundance tables. The user can always override the workflow in the UI.

## 1. RNA-seq differential expression (`rnaseq_de`)

1. **Feature filtering**: retain features with total counts ≥ `min_count` (default 10).
2. **Size factors**: DESeq2-style median-of-ratios on features positive in all samples (`app/core/stats_utils.py:deseq_size_factors`), normalized to geometric mean 1.
3. **Normalized expression**: `log2(counts / size_factors + 1)`, plus CPM.
4. **QC**: library-size CV, Spearman sample correlation heatmap, PCA, replicate count per group.
5. **Differential test** between the two largest groups:
   - ≥6 samples and ≤6000 features: per-gene negative-binomial GLM (`statsmodels` `NegativeBinomial` with method-of-moments dispersion) Wald test on the group coefficient.
   - Otherwise: Welch's t-test on size-factor-normalized log2 expression.
6. **FDR**: Benjamini–Hochberg across all tested features; significance requires `q_value < 0.05` and `|log2FC| ≥ lfc_threshold` (default 1.0).
7. **Outputs**: volcano, MA, top-feature bar chart, full DE table CSV, normalized counts CSV.
8. **R cross-check** (when R + `jsonlite` exist): independent `t.test` + `p.adjust("BH")` + `prcomp` results stored in `metrics.r_crosscheck`.

> **Note:** For >2 groups, only the two largest groups are compared pairwise and a warning is added. For publication, use DESeq2/edgeR with the full design formula including batch covariates.

## 2. FASTQ read QC (`fastq_qc`)

Streams up to `BIOLENS_MAX_FASTQ_READS` (default 100,000) reads per file with no Java/FastQC dependency:
- per-position mean Phred quality (Q), Q20/Q30 base percentages,
- GC% overall and per cycle, read-length distribution, N%,
- duplicate rate estimated from exact sequence prefixes (capped sample),
- adapter motif screening (TruSeq / Nextera-like motifs), overrepresented sequence.

## 3. DNA-seq VCF variant analysis (`dna_vcf`)

Pure-Python VCF parser:
- SNV / insertion / deletion / MNP / multi-allelic classification,
- transition/transversion ratio (typical germline WGS ≈ 2.0–2.2; exome often ≥3),
- QUAL distribution, QUAL≥30 fraction, PASS rate, INFO `DP` and `AF` spectrum,
- per-contig variant density and heterozygous/homozygous-alt genotype ratio.

## 4. 16S/ITS amplicon profiling (`amplicon`)

- **Alpha diversity**: observed features, Shannon, Simpson, Chao1.
- **Beta diversity**: Bray-Curtis and Jaccard distance matrices with classical PCoA.
- **Composition**: top 15 features by mean relative abundance.
- **Differential taxa**: Welch test on log2(CPM+1) between the two largest groups with BH FDR.

Because community data are compositional, the report recommends ANCOM-BC / ALDEx2 / MaAsLin2 and PERMANOVA as follow-up.

## 5. Genome / assembly FASTA QC (`genomics_fasta`)

- Contiguity: N50, L50, N90, L90, longest/shortest/mean/median length, total length.
- Composition: genome-wide and per-contig GC%, ambiguous `N` percentage.
- When ≥2 FASTAs are uploaded: pairwise k-mer Jaccard similarity (`k=21`, step 5) as a lightweight ANI proxy for detecting near-duplicate genomes/strains.

## 6. Generic tabular EDA (`generic_table`)

Schema/dtypes/cardinality/missingness, duplicated rows, descriptive statistics, histograms of numeric columns, standardized PCA and Isolation Forest outlier screening.

## Interpretation & Next Steps

`app/llm/interpreter.py` feeds `insights_input` + QC flags into the local Qwen model with self-consistency. `app/llm/heuristics.py` supplies a deterministic fallback and guards the verdict. Recommended next steps are concrete commands (fastp, bwa-mem2, bcftools, DESeq2, clusterProfiler, CheckM2, GTDB-Tk, ANCOM-BC, etc.) with priority and rationale.
