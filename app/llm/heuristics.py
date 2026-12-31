"""Deterministic workflow inference and rule-based interpretation fallback.

Used to (a) ground the local LLM with factual priors, and (b) keep the tool
fully functional when Ollama is offline or returns unusable output.
"""
from __future__ import annotations

from collections import Counter
from typing import Any

WORKFLOW_CATALOG = {
    "rnaseq_de": {
        "name": "RNA-seq Differential Expression",
        "description": "Normalization, PCA, QC, negative-binomial/Welch differential expression, volcano & MA plots.",
        "inputs": "CSV/TSV gene × sample count matrix (+ optional sample metadata)",
    },
    "fastq_qc": {
        "name": "FASTQ Read Quality Control",
        "description": "Per-cycle Phred quality, Q20/Q30, GC, duplication, adapter and ambiguous-base screening.",
        "inputs": "FASTQ / FASTQ.gz raw sequencing reads",
    },
    "dna_vcf": {
        "name": "DNA-seq Variant Analysis",
        "description": "Variant class breakdown, Ti/Tv, QUAL/FILTER, allele-frequency spectrum, per-contig density.",
        "inputs": "VCF variant calls",
    },
    "amplicon": {
        "name": "16S/ITS Microbiome Profiling",
        "description": "Alpha diversity (Shannon, Simpson, Chao1), Bray-Curtis/Jaccard PCoA, differential taxa.",
        "inputs": "ASV/OTU/taxa × sample abundance table",
    },
    "genomics_fasta": {
        "name": "Genome / Assembly QC",
        "description": "Contig count, N50/L50, GC%, ambiguous bases, k-mer similarity between genomes.",
        "inputs": "FASTA / FASTA.gz assemblies or genomes",
    },
    "generic_table": {
        "name": "Exploratory Tabular Analysis",
        "description": "Schema profiling, missingness, distributions, PCA, outlier screening.",
        "inputs": "Any CSV/TSV/Excel/JSON table",
    },
}


TABULAR_KINDS = {"numeric_matrix", "table", "csv", "tsv", "txt", "json", "jsonl", "xlsx", "xls"}

_AMP_TOKENS = {
    "asv", "asvs", "otu", "otus", "taxa", "taxon", "taxonomy", "phylum", "genus", "species",
    "amplicon", "microbiome", "metagenome", "metagenomic", "metagenomics", "silva", "unite", "16s", "18s",
}
_RNA_TOKENS = {
    "gene", "genes", "geneid", "transcript", "transcripts", "ensembl", "ensg", "ensmusg", "enst",
    "rnaseq", "htseq", "featurecounts", "counts", "count", "tpm", "fpkm", "rpkm", "expression",
    "expr", "deseq", "edger",
}
# Which detected file kinds can legitimately feed each workflow.
_WORKFLOW_KIND_REQUIREMENTS: dict[str, set[str]] = {
    "fastq_qc": {"fastq"},
    "dna_vcf": {"vcf"},
    "genomics_fasta": {"fasta"},
    "rnaseq_de": {"numeric_matrix"},
    "amplicon": {"numeric_matrix"},
    "generic_table": TABULAR_KINDS,
}


def _name_tokens(text: str) -> set[str]:
    import re
    spaced = re.sub(r"[^0-9A-Za-z]+", " ", str(text))
    spaced = re.sub(r"(?<=[a-z0-9])(?=[A-Z])", " ", spaced)
    return {tok.lower() for tok in spaced.split() if tok}


def _matrix_hint(files: list[dict[str, Any]]) -> str | None:
    """Only a confirmed numeric_matrix with omics vocabulary maps to an omics workflow."""
    for f in files:
        if f.get("kind") != "numeric_matrix":
            continue
        tokens: set[str] = set(_name_tokens(f.get("name", "")))
        for col in f.get("header", []) or []:
            tokens |= _name_tokens(col)
        if tokens & _AMP_TOKENS:
            return "amplicon"
        if tokens & _RNA_TOKENS:
            return "rnaseq_de"
    return None


def filter_workflows(workflows: list[str] | None, manifest: dict[str, Any]) -> list[str]:
    """Drop workflow IDs that are not supported by the manifest's detected file kinds."""
    kinds = {f.get("kind") for f in manifest.get("files", [])}
    out: list[str] = []
    for wf in workflows or []:
        key = str(wf).strip().lower()
        if key not in WORKFLOW_CATALOG or key in out:
            continue
        required = _WORKFLOW_KIND_REQUIREMENTS.get(key)
        if required and not (kinds & required):
            continue
        out.append(key)
    return out


def heuristic_recommend(manifest: dict[str, Any]) -> dict[str, Any]:
    """Infer workflows from file signatures and header/column vocabulary."""
    files = manifest.get("files", [])
    kinds = Counter(f["kind"] for f in files)
    workflows: list[str] = []
    if kinds.get("fastq"):
        workflows.append("fastq_qc")
    if kinds.get("vcf"):
        workflows.append("dna_vcf")
    if kinds.get("fasta"):
        workflows.append("genomics_fasta")
    matrix_hint = None
    if kinds.get("numeric_matrix"):
        matrix_hint = _matrix_hint(files)
        # A numeric matrix without gene/OTU vocabulary is generic data, never RNA-seq.
        workflows.append(matrix_hint or "generic_table")
    if not workflows:
        workflows.append("generic_table")

    primary = workflows[0]
    reasons = {
        "rnaseq_de": "Numeric feature × sample matrix with gene/count-like headers matches RNA-seq differential expression.",
        "fastq_qc": "Raw FASTQ reads detected; per-cycle quality and composition QC is the mandatory first step.",
        "dna_vcf": "VCF variant calls detected; variant classification and quality metrics are applicable.",
        "amplicon": "Abundance table with marker-gene/taxonomic vocabulary matches 16S/ITS amplicon profiling.",
        "genomics_fasta": "FASTA sequence/assembly detected; contiguity and composition QC is applicable.",
        "generic_table": "Tabular input without sequencing/omics signatures; exploratory profiling is the appropriate analysis.",
    }
    param_hints = {}
    if primary == "rnaseq_de":
        param_hints = {"min_count": 10, "lfc_threshold": 1.0}
    return {
        "primary_workflow": primary,
        "workflows": workflows,
        "rationale": reasons.get(primary, ""),
        "confidence": 0.78 if matrix_hint else 0.7,
        "params": param_hints,
        "source": "deterministic_heuristic",
        "detected_kinds": dict(kinds),
    }


def heuristic_interpret(result: dict[str, Any], workflow: str) -> dict[str, Any]:
    """Generate grounded, honest interpretation without an LLM."""
    flags = result.get("quality_flags", [])
    fails = [f for f in flags if f["severity"] == "fail"]
    warns = [f for f in flags if f["severity"] == "warn"]
    passes = [f for f in flags if f["severity"] == "pass"]
    summary = result.get("summary", {})
    metrics = result.get("metrics", {})
    verdict = "FAIL" if fails else ("REVIEW" if warns else "PASS")
    summary_bits = "; ".join(f"{k}: {v}" for k, v in list(summary.items())[:5])

    findings = [
        f"Computed headline metrics — {summary_bits}.",
        f"Quality checks: {len(passes)} passed, {len(warns)} warnings, {len(fails)} failures.",
    ]
    for f in warns[:5]:
        findings.append(f"Attention needed ({f['check']}): {f['message']}")
    for f in fails[:3]:
        findings.append(f"Critical issue ({f['check']}): {f['message']}")

    next_steps: list[dict[str, str]] = []
    if workflow == "fastq_qc":
        next_steps = [
            {"priority": "high", "action": "Trim adapters and low-quality 3' tails",
             "tool": "fastp -i R1.fastq.gz -I R2.fastq.gz -o clean_R1.fastq.gz -O clean_R2.fastq.gz",
             "reason": "Improves alignment rate and reduces spurious variant calls."},
            {"priority": "high", "action": "Align cleaned reads to a reference genome",
             "tool": "bwa-mem2 index ref.fa && bwa-mem2 mem -t 8 ref.fa clean_R1.fastq.gz clean_R2.fastq.gz | samtools sort -o aligned.bam",
             "reason": "Required before variant calling or expression quantification."},
            {"priority": "medium", "action": "Verify library prep and sequencing depth",
             "tool": "Compare Q30 and duplication against the sequencing provider's run metrics",
             "reason": "Distinguishes PCR bias from biological duplication."},
        ]
    elif workflow == "rnaseq_de":
        next_steps = [
            {"priority": "high", "action": "Confirm sample-to-group assignments and replicate structure",
             "tool": "Review sample metadata and the PCA / correlation plots in this report",
             "reason": "Group-label errors are the most common cause of spurious DE results."},
            {"priority": "high", "action": "Validate DE genes with an independent Bioconductor pipeline",
             "tool": "R: DESeq2::DESeqDataSetFromMatrix() → DESeq() → results()",
             "reason": "Adds shrinkage of log2FC and empirical dispersion trend estimation."},
            {"priority": "medium", "action": "Perform functional enrichment on significant genes",
             "tool": "clusterProfiler::enrichGO() / g:Profiler / ReactomePA",
             "reason": "Converts a gene list into biological pathways and processes."},
            {"priority": "medium", "action": "Check batch effects and library depth covariates",
             "tool": "limma::removeBatchEffect() or DESeq2 design = ~ batch + condition",
             "reason": "Prevents technical confounding from driving differential signal."},
        ]
    elif workflow == "dna_vcf":
        next_steps = [
            {"priority": "high", "action": "Apply variant hard filtering / VQSR",
             "tool": "bcftools filter -i 'QUAL>=30 && DP>=10' -o filtered.vcf.gz calls.vcf.gz",
             "reason": "Removes low-confidence calls before downstream interpretation."},
            {"priority": "medium", "action": "Annotate variants with functional consequences",
             "tool": " Ensembl VEP / ANNOVAR / snpEff",
             "reason": "Links variants to genes, coding impact and known ClinVar/dbSNP records."},
            {"priority": "medium", "action": "Check contamination and sample identity",
             "tool": "VerifyBamID or het/hom-alt ratio and Ti/Tv vs expected assay type",
             "reason": "Flags sample swaps and cross-contamination."},
        ]
    elif workflow == "amplicon":
        next_steps = [
            {"priority": "high", "action": "Assign taxonomy with a curated reference database",
             "tool": "QIIME 2 classifier / Kraken2 / SILVA or GTDB",
             "reason": "Feature IDs alone cannot reveal which taxa are present."},
            {"priority": "medium", "action": "Normalize for compositionality",
             "tool": "ANCOM-BC, ALDEx2 or MaAsLin2 on rarefied / CLR-transformed data",
             "reason": "Standard Welch tests on relative abundances can inflate false positives."},
            {"priority": "medium", "action": "Inspect beta-diversity clustering by group and metadata",
             "tool": "PERMANOVA (vegan::adonis2) on Bray-Curtis distances",
             "reason": "Tests whether community composition differs significantly between conditions."},
        ]
    elif workflow == "genomics_fasta":
        next_steps = [
            {"priority": "high", "action": "Assess completeness and contamination with marker genes",
             "tool": "CheckM2 / BUSCO",
             "reason": "N50 alone does not measure genome completeness."},
            {"priority": "high", "action": "Identify organism and closest reference genomes",
             "tool": "GTDB-Tk, Kraken2 or NCBI BLAST+",
             "reason": "Establishes taxonomic identity and detects mislabeled isolates."},
            {"priority": "medium", "action": "Annotate genes and functional pathways",
             "tool": "Prokka / Bakta / eggNOG-mapper",
             "reason": "Turns assembled contigs into interpretable gene catalogs."},
        ]
    else:
        next_steps = [
            {"priority": "high", "action": "Clean schema, types and missing values",
             "tool": "Impute or drop high-missingness columns; encode categorical variables",
             "reason": "Ensures downstream models are not biased by missing data."},
            {"priority": "medium", "action": "Investigate flagged outliers and duplicate records",
             "tool": "Inspect PCA extremes and distribution histograms in this report",
             "reason": "Distinguishes data-entry errors from genuine biological extremes."},
            {"priority": "medium", "action": "Specify an explicit analysis design",
             "tool": "Upload a sample metadata sheet or select a workflow in the UI",
             "reason": "Enables supervised statistics rather than exploratory summaries only."},
        ]

    caveats = [
        "Automated heuristics cannot replace experimental design review; verify group assignments and replicates.",
        "Multiple-testing correction assumes independent tests; correlated features may need empirical FDR calibration.",
        "This local 4B-parameter model may make interpretive errors; treat its narrative as decision support, not ground truth.",
    ]
    if workflow == "rnaseq_de" and isinstance(metrics.get("design_note"), str):
        caveats.append(metrics["design_note"])
    return {
        "executive_summary": f"{result.get('title', 'Analysis')} completed. Verdict: {verdict}. {summary_bits}.",
        "quality_verdict": verdict,
        "key_findings": findings,
        "biological_interpretation": (
            "Deterministic interpretation mode (LLM unavailable). "
            "Computed statistics and QC flags above are reliable; biological pathway claims require domain review."
        ),
        "recommended_next_steps": next_steps,
        "caveats_and_risks": caveats,
        "llm_used": False,
        "consensus": "deterministic_fallback",
    }
