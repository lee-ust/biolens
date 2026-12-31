# Workflows & Statistical Methods

## Format detection

`app/core/ingest.py` inspects the first lines of each file (decompressed on the fly; gzip/bzip2/xz are recognised by magic bytes, not by extension) and computes a SHA-256 digest:
- `@header / + / seq / qual` with quality lengths compatible with sequence lengths → `fastq`
- `>header` → `fasta`
- `##fileformat=VCF` or `#CHROM ... POS` → `vcf`
- GFF/GTF/BED/SAM column signatures → `gff` / `bed` / `sam`
- `.zip` / `.tar.gz` / `.tgz` → `archive` (expanded before detection; the contained files are sniffed individually)
- Excel workbooks → `xlsx` / `xls`; JSON objects/lists and JSON Lines → `json` / `jsonl`
- Delimited tables → `table` or `numeric_matrix` (see below)

Detection is **conservative**: a file is only labelled with a sequencing format when its content matches the format's structural rules. A file merely named `foo.fastq` that does not contain FASTQ records is reported as `unknown`.

### Delimited tables: `numeric_matrix` vs `table`

A table is classified as `numeric_matrix` only when there is positive omics evidence:
- **Header vocabulary** – count/sample/first-column names such as `gene`, `transcript`, `feature`, `OTU`, `ASV`, `taxon`, `phylum`, `genus`, `species`, `count`, `16S`; or
- **Feature-ID patterns** in the first column – e.g. `ENSG00000…`, `ASV_001`, `OTU_1`, `k__Bacteria`, `gene_1`; or
- **Structure** – an identifier first column plus several sample-like columns (`ctrl_1`, `trt_2`, `S1`, …) holding non-negative count-like or bounded values.

Tables that instead look clinical/survey/business (`patient`, `age`, `BMI`, `diagnosis`, `smoking`, `revenue`, …) are always `table`, as is numeric data without omics evidence. Only `numeric_matrix` files are eligible for `rnaseq_de` and `amplicon`; `table` never triggers them.

`app/llm/heuristics.py:filter_workflows()` enforces this for every plan (LLM or heuristic): `fastq_qc` requires FASTQ, `dna_vcf` requires VCF, `genomics_fasta` requires FASTA, `rnaseq_de`/`amplicon` require a `numeric_matrix`, and `generic_table` accepts any tabular file. The user can still pick another supported workflow manually in the UI.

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

> **Single-group designs:** when metadata (or sample-name prefixes) yield only one group, no differential test is performed. The workflow still reports size factors, normalized counts, sample correlation, PCA and QC flags (including an "Experimental design" warning), with `comparison = "not performed (single group)"`, so you can inspect the matrix before supplying real groups.

Only files detected as `numeric_matrix` are accepted as the count matrix; selecting `rnaseq_de` on a plain clinical or generic table stops with a clear error explaining that a gene × sample count matrix is required.

## 2. FASTQ read QC (`fastq_qc`)

Streams up to `BIOLENS_MAX_FASTQ_READS` (default 100,000) reads per file with no Java/FastQC dependency:
- per-position mean Phred quality (Q), Q20/Q30 base percentages,
- GC% overall and per cycle, read-length distribution, N%,
- duplicate rate estimated from exact sequence prefixes (capped sample),
- adapter motif screening (TruSeq / Nextera-like motifs), overrepresented sequence.

### Robust FASTQ parsing

`app/core/parsers.py:iter_fastq()` is a tolerant streaming state machine rather than a `readlines()` loop:

- CRLF line endings, blank lines between records, sequence/quality lines wrapped over multiple lines, and a repeated `@header` after the `+` separator are all accepted.
- Lines that appear where a record header is expected but do not start with `@` are skipped and counted as stray lines (`skipped_lines`).
- If a new `@` header appears where sequence lines were expected, the abandoned record is counted as malformed and parsing resynchronises on that header.
- A file that ends mid-record (no `+` line, or quality block shorter than the sequence) counts the final partial record as truncated and stops; every complete record before it is analysed.
- Sequences longer than 5 Mb or more than 2,000 wrapped lines without a `+` line are treated as "not FASTQ" and raise a clear error instead of exhausting memory.
- Every file is processed independently: a corrupted or empty FASTQ contributes an empty QC row with a `parse_note` instead of aborting the whole run. QC flags report "FASTQ parsing" (warn) and "FASTQ resilience" (info) with the number of tolerated truncated records, malformed records and stray lines.

Programmatic callers that need strict validation can pass `strict=True` to `iter_fastq()`.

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

Only files detected as `numeric_matrix` are accepted. If all samples appear to belong to one group, alpha/beta diversity and composition are still computed but the differential-taxa step is skipped (empty table, "Experimental design" warning, `single_group = true`).

## 5. Genome / assembly FASTA QC (`genomics_fasta`)

- Contiguity: N50, L50, N90, L90, longest/shortest/mean/median length, total length.
- Composition: genome-wide and per-contig GC%, ambiguous `N` percentage.
- When ≥2 FASTAs are uploaded: pairwise k-mer Jaccard similarity (`k=21`, step 5) as a lightweight ANI proxy for detecting near-duplicate genomes/strains.

## 6. Generic tabular EDA (`generic_table`)

Schema/dtypes/cardinality/missingness, duplicated rows, descriptive statistics, histograms of numeric columns, standardized PCA and Isolation Forest outlier screening.

## Interpretation & Next Steps

`app/llm/interpreter.py` feeds `insights_input` + QC flags into the local Qwen model with self-consistency. `app/llm/heuristics.py` supplies a deterministic fallback and guards the verdict. Recommended next steps are concrete commands (fastp, bwa-mem2, bcftools, DESeq2, clusterProfiler, CheckM2, GTDB-Tk, ANCOM-BC, etc.) with priority and rationale.
