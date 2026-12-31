"""File ingestion, content sniffing and dataset manifest construction.

Sniffing is deliberately conservative: a file is only labelled with a
sequencing format when its *content* (or a strong extension + compatible
content) supports it, and generic tables are never promoted to an omics
matrix unless the header/data carry real feature-by-sample evidence.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from app.config import MAX_FASTQ_READS, MAX_TABLE_ROWS
from app.core.textio import detect_compression, open_text as _open_text, strip_compression_suffix

FASTQ_SUFFIXES = {".fq", ".fastq", ".fnq"}
FASTA_SUFFIXES = {".fa", ".fasta", ".fna", ".faa", ".ffn", ".frn", ".fas", ".fsa", ".mpfa"}
TABLE_SUFFIXES = {".csv", ".tsv", ".tab", ".txt", ".dat", ".out", ".data"}
EXCEL_SUFFIXES = {".xlsx", ".xls"}
JSON_SUFFIXES = {".json", ".jsonl"}
ARCHIVE_SUFFIXES = {".zip", ".tar", ".tgz", ".tbz2", ".txz"}

# Words that suggest the column is a biological feature identifier.
STRONG_OMICS_WORDS = {
    "gene", "genes", "transcript", "transcripts", "ensembl", "ensg", "ensmusg", "enst",
    "otu", "otus", "asv", "asvs", "taxon", "taxa", "taxonomy", "species", "genus",
    "phylum", "kingdom", "protein", "proteins", "probe", "probes", "mirna", "lncrna",
    "metabolite", "metabolites", "unigene", "sseqid", "qseqid", "refseq", "hgnc",
}
FIRST_COL_OMICS_WORDS = STRONG_OMICS_WORDS | {"feature", "features", "locus", "loci", "contig", "kmer", "seq", "sequence"}
# Words typical for record-level (clinical / survey / business) tables.
CLINICAL_WORDS = {
    "patient", "patients", "subject", "subjects", "participant", "participants", "respondent",
    "customer", "employee", "student", "respondent", "age", "gender", "sex", "bmi", "ethnicity",
    "race", "education", "educationlevel", "income", "marital", "smoking", "smoker", "diagnosis",
    "disease", "diseases", "outcome", "outcomes", "symptom", "symptoms", "allergy", "allergies",
    "medication", "medications", "hospital", "clinic", "visit", "admission", "mortality",
    "survival", "insurance", "comorbidity", "asthma", "cancer", "diabetes", "depression",
    "eczema", "wheezing", "ethnicity", "pollution", "pollen",
}
SAMPLE_GROUP_WORDS = {
    "control", "controls", "ctrl", "treat", "treated", "treatment", "wt", "wildtype", "ko",
    "knockout", "mut", "mutant", "mock", "sham", "case", "cases", "healthy", "disease",
    "normal", "tumor", "tumour", "vehicle", "drug", "dose", "rep", "replicate", "replicates",
    "sample", "samples", "lib", "library", "lane", "run", "donor", "timepoint", "untreated",
    "infected", "stimulated", "baseline", "pre", "post", "condition", "group",
}
_FEATURE_ID_RE = re.compile(
    r"^(?:ENS[A-Z]*G?\d{5,}(?:\.\d+)?|(?:OTU|ASV)[_-]?\d+|(?:[kpcofgs])__\S+|(?:gene|contig|scaffold)[_-]?\d+)$",
    re.IGNORECASE,
)
_SAMPLE_COL_RE = re.compile(
    r"^(?:s|sample|smp|rep|lib|lane|run)[_-]?\d+$|^(?:srr|err|drr|gsm|gse|prjna|srm)[_-]?\d+$|^[a-z]{1,3}[_-]?\d+$",
    re.IGNORECASE,
)
_SEQ_ALPHA_RE = re.compile(r"^[A-Za-z*.-]+$")
_IUPAC_SEQ_RE = re.compile(r"^[ACGTUNRYKMSWBDHVacgtunrykmswbdhv*.-]+$")
_EMPTY_TOKENS = {"", "na", "nan", "null", "none", "inf", "-inf"}
# How many leading non-empty lines may precede the first '@' header of a FASTQ
# (files that were sliced or concatenated in the middle of a record).
_FASTQ_PREAMBLE_SCAN = 20


@dataclass
class FileInfo:
    name: str
    rel_path: str
    size_bytes: int
    sha256: str
    kind: str
    compression: str | None = None
    delimiter: str | None = None
    n_lines: int | None = None
    n_records: int | None = None
    n_columns: int | None = None
    header: list[str] = field(default_factory=list)
    sample_lines: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def sha256_file(path: Path, chunk_size: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _iter_lines(path: Path, limit: int | None = None):
    with _open_text(path) as handle:
        for idx, line in enumerate(handle):
            if limit is not None and idx >= limit:
                break
            yield line.rstrip("\r\n")


def _guess_delimiter(header_line: str) -> str:
    candidates = ("\t", ",", ";", "|")
    counts = {c: header_line.count(c) for c in candidates}
    best = max(candidates, key=lambda c: counts[c])
    return best if counts[best] >= 1 else ","


def _split_row(line: str, delimiter: str) -> list[str]:
    try:
        return next(csv.reader([line], delimiter=delimiter))
    except Exception:  # noqa: BLE001 - malformed quoting should never break sniffing
        return line.split(delimiter)


def _tokens(text: str) -> list[str]:
    """Split camelCase / snake_case / kebab-case names into lower-case tokens."""
    spaced = re.sub(r"[^0-9A-Za-z]+", " ", str(text))
    spaced = re.sub(r"(?<=[a-z0-9])(?=[A-Z])", " ", spaced)
    return [tok.lower() for tok in spaced.split() if tok]


def _to_float(value: Any) -> float | None:
    text = str(value).strip().replace(" ", "")
    if text.lower() in _EMPTY_TOKENS:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _is_sample_column(name: str) -> bool:
    if set(_tokens(name)) & SAMPLE_GROUP_WORDS:
        return True
    return bool(_SAMPLE_COL_RE.match(name.strip()))


# ---------------------------------------------------------------------------
# Sequence-format sniffing
# ---------------------------------------------------------------------------
def _is_seq_line(line: str) -> bool:
    compact = line.strip().replace(" ", "")
    if len(compact) < 3:
        return False
    return bool(_SEQ_ALPHA_RE.match(compact))


def _looks_like_fastq(lines: list[str]) -> bool:
    """Standard or wrapped FASTQ: header, sequence, '+', quality (length matched)."""
    if len(lines) < 2 or not lines[0].startswith("@"):
        return False
    upper = min(len(lines) - 1, 8)
    for idx in range(2, upper):
        plus = lines[idx]
        if not plus.startswith("+"):
            continue
        seq = lines[idx - 1].strip()
        if not seq or not _SEQ_ALPHA_RE.match(seq.replace(" ", "")):
            continue
        qual = lines[idx + 1].strip() if idx + 1 < len(lines) else ""
        if not qual:
            continue
        if not all(33 <= ord(ch) <= 126 for ch in qual):
            continue
        if len(qual) >= max(1, int(0.5 * len(seq))) and len(qual) <= 2 * len(seq) + 2:
            return True
    return False


def _looks_like_vcf_record(line: str) -> bool:
    parts = line.split("\t")
    if len(parts) < 8 or not parts[0].strip():
        return False
    if not parts[1].strip().isdigit():
        return False
    ref = parts[3].strip().upper()
    alt = parts[4].strip()
    if not ref or not alt or any(ch not in "ACGTN" for ch in ref):
        return False
    return True


def _looks_like_gff_line(line: str) -> bool:
    parts = line.split("\t")
    if len(parts) < 9:
        return False
    return (
        parts[3].strip().isdigit()
        and parts[4].strip().isdigit()
        and parts[6].strip() in {"+", "-", ".", "?"}
        and parts[7].strip() in {"0", "1", "2", "."}
    )


def _looks_like_bed_line(line: str) -> bool:
    parts = line.split("\t")
    if len(parts) < 3:
        return False
    chrom = parts[0].strip().lower()
    if not (chrom.startswith("chr") or chrom.startswith("scaffold") or chrom.startswith("contig")):
        return False
    return parts[1].strip().isdigit() and parts[2].strip().isdigit()


def _looks_like_sam_record(line: str) -> bool:
    parts = line.split("\t")
    if len(parts) < 11 or not parts[1].strip().isdigit():
        return False
    if not re.match(r"^\d+[MIDNSHP=X]", parts[5].strip()):
        return False
    return bool(re.match(r"^[ACGTN=*]+$", parts[9].strip().upper() or "*"))


def _sniff_sequence(lines: list[str], stem_suffix: str = "") -> str | None:
    """Distinguish FASTA / FASTQ / VCF / BED / GTF / GFF / SAM from real content."""
    non_empty = [ln.strip() for ln in lines if ln.strip()]
    if not non_empty:
        return None
    first = non_empty[0]
    joined = "\n".join(non_empty[:8])

    if first.startswith("@"):
        if _looks_like_fastq(non_empty):
            return "fastq"
        # Truncated / header-only FASTQ: fall back on a sequencing extension
        if stem_suffix in FASTQ_SUFFIXES and len(non_empty) >= 2 and _is_seq_line(non_empty[1]):
            return "fastq"
        if any(ln.startswith("@HD") or ln.startswith("@SQ") for ln in non_empty[:20]):
            return "sam"
        return None

    if first.startswith(">"):
        if any(_is_seq_line(ln) for ln in non_empty[1:8] if not ln.startswith(">")):
            return "fasta"
        if stem_suffix in FASTA_SUFFIXES and len(non_empty) >= 2:
            return "fasta"
        return None

    if joined.startswith("##fileformat=VCF") or (
        first.startswith("#CHROM") and "\t" in first and "POS" in first
    ):
        return "vcf"
    if _looks_like_vcf_record(first):
        return "vcf"

    if first.startswith("##gff-version") or _looks_like_gff_line(first):
        return "gff"

    if any(ln.startswith(("@HD", "@SQ", "@RG", "@PG")) for ln in non_empty[:20]):
        return "sam"
    if _looks_like_sam_record(first):
        return "sam"

    if first.startswith(("track", "browser")) or _looks_like_bed_line(first):
        return "bed"

    # Files sliced or concatenated mid-record start with the tail of a previous
    # record before the first '@' header. Scan a short preamble for the first
    # genuine FASTQ record so those files are still recognised.
    for idx in range(1, min(len(non_empty), _FASTQ_PREAMBLE_SCAN)):
        if non_empty[idx].startswith("@") and _looks_like_fastq(non_empty[idx:]):
            return "fastq"
    return None


# ---------------------------------------------------------------------------
# Table classification (generic vs. omics feature x sample matrix)
# ---------------------------------------------------------------------------
def _classify_table(header: list[str], rows: list[list[str]], delimiter: str) -> tuple[str, dict[str, Any]]:
    """Distinguish a genuine feature x sample omics matrix from a generic table."""
    header = [str(h).strip() for h in header]
    meta: dict[str, Any] = {}
    if len(header) < 3:
        meta["reason"] = "fewer than 3 columns"
        return "table", meta
    data_cols = header[1:]
    rows = [r for r in rows if len(r) >= 2]

    numeric_cols = 0
    numeric_values: list[float] = []
    for col_idx in range(1, len(header)):
        vals = [r[col_idx].strip() for r in rows if col_idx < len(r) and str(r[col_idx]).strip() != ""]
        if not vals:
            continue
        parsed = [v for v in (_to_float(x) for x in vals) if v is not None]
        if len(parsed) >= max(2, int(0.8 * len(vals))):
            numeric_cols += 1
            numeric_values.extend(parsed)
    numeric_col_frac = numeric_cols / max(1, len(data_cols))
    if numeric_cols < 2 or not rows:
        meta["numeric_columns"] = numeric_cols
        meta["reason"] = "insufficient numeric columns for a matrix"
        return "table", meta

    int_frac = sum(1 for v in numeric_values if abs(v - round(v)) < 1e-6) / max(1, len(numeric_values))
    nonneg_frac = sum(1 for v in numeric_values if v >= 0) / max(1, len(numeric_values))
    bounded_frac = sum(1 for v in numeric_values if 0.0 <= v <= 1.0001) / max(1, len(numeric_values))

    first_values = [r[0].strip() for r in rows if r and str(r[0]).strip()]
    first_numeric_frac = (
        sum(1 for v in first_values if _to_float(v) is not None) / max(1, len(first_values))
    )
    feature_id_frac = (
        sum(1 for v in first_values if _FEATURE_ID_RE.match(v)) / max(1, len(first_values))
    )

    header_tokens = [_tokens(h) for h in header]
    flat_tokens = {tok for toks in header_tokens for tok in toks}
    first_col_tokens = set(header_tokens[0]) if header_tokens else set()
    clinical_hit = bool(flat_tokens & CLINICAL_WORDS)
    vocab_hit = bool(flat_tokens & STRONG_OMICS_WORDS) or bool(first_col_tokens & FIRST_COL_OMICS_WORDS)
    feature_ids = bool(first_values) and feature_id_frac >= 0.5
    sample_like_ratio = sum(1 for c in data_cols if _is_sample_column(c)) / max(1, len(data_cols))
    count_like = int_frac >= 0.7 and nonneg_frac >= 0.95
    abundance_like = nonneg_frac >= 0.95 and bounded_frac >= 0.9
    first_col_is_identifier = first_numeric_frac < 0.5

    strong_evidence = vocab_hit or feature_ids
    if strong_evidence:
        is_matrix = True
        evidence = "header_vocabulary" if vocab_hit else "feature_ids"
    elif clinical_hit:
        is_matrix = False
        evidence = None
    else:
        is_matrix = (
            sample_like_ratio >= 0.5
            and first_col_is_identifier
            and (count_like or abundance_like)
        )
        evidence = "sample_columns" if is_matrix else None

    meta.update({
        "numeric_columns": numeric_cols,
        "numeric_column_fraction": round(numeric_col_frac, 2),
        "integer_fraction": round(int_frac, 2),
        "sample_like_columns": round(sample_like_ratio, 2),
        "clinical_like_headers": clinical_hit,
        "omics_evidence": evidence,
    })
    if evidence:
        meta["candidate_sample_columns"] = data_cols[:12]
    return ("numeric_matrix" if is_matrix else "table"), meta


# ---------------------------------------------------------------------------
# Line counting helpers
# ---------------------------------------------------------------------------
def _count_lines(path: Path) -> int:
    count = 0
    with _open_text(path) as handle:
        for _ in handle:
            count += 1
    return count


def _count_fasta_records(path: Path) -> int:
    count = 0
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                count += 1
    return count


def _count_noncomment_lines(path: Path) -> int:
    count = 0
    with _open_text(path) as handle:
        for line in handle:
            if line.strip() and not line.startswith("#"):
                count += 1
    return count


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def sniff_file(path: Path, rel_path: str | None = None) -> FileInfo:
    """Inspect a single uploaded file and classify it conservatively."""
    rel_path = rel_path or path.name
    suffix = path.suffix.lower()
    stem_suffix = Path(strip_compression_suffix(path.name)).suffix.lower()
    compression = detect_compression(path) or (suffix.lstrip(".") if suffix in (".gz", ".bz2", ".xz") else None)
    sample = list(_iter_lines(path, limit=30))
    non_empty = [line for line in sample if line.strip()]
    header_line = non_empty[0] if non_empty else ""
    delimiter = _guess_delimiter(header_line) if header_line else None

    info = FileInfo(
        name=path.name,
        rel_path=rel_path.replace("\\", "/"),
        size_bytes=path.stat().st_size,
        sha256=sha256_file(path),
        kind="unknown",
        compression=compression,
        delimiter=delimiter,
        sample_lines=sample[:8],
    )

    seq_kind = _sniff_sequence(sample, stem_suffix)
    if seq_kind:
        info.kind = seq_kind
        info.n_lines = _count_lines(path)
        if seq_kind == "fastq":
            info.n_records = info.n_lines // 4 if info.n_lines else 0
            if info.n_records and info.n_records > MAX_FASTQ_READS:
                info.notes.append(
                    f"FASTQ has {info.n_records:,} reads; QC will stream the first "
                    f"{MAX_FASTQ_READS:,} reads for predictable runtime."
                )
        elif seq_kind == "fasta":
            info.n_records = _count_fasta_records(path)
        elif seq_kind in ("vcf", "gff", "bed", "sam"):
            info.n_records = _count_noncomment_lines(path)
        return info

    if stem_suffix in ARCHIVE_SUFFIXES or suffix in ARCHIVE_SUFFIXES:
        info.kind = "archive"
        info.notes.append(
            "Archive was not expanded (unsupported, truncated or empty). "
            "Re-upload a complete .zip/.tar.gz or upload the extracted files directly."
        )
        return info

    if stem_suffix in EXCEL_SUFFIXES:
        info.kind = stem_suffix.lstrip(".")
        info.notes.append("Excel workbook; parsed as a table during analysis.")
        return info

    if stem_suffix in JSON_SUFFIXES:
        info.kind = stem_suffix.lstrip(".")
        info.n_lines = _count_lines(path)
        return info

    if stem_suffix in TABLE_SUFFIXES or stem_suffix == "":
        header = [c.strip() for c in _split_row(header_line, delimiter or ",")] if header_line else []
        rows = [_split_row(line, delimiter or ",") for line in non_empty[1:26]]
        kind, meta = _classify_table(header, rows, delimiter or ",")
        info.kind = kind
        info.header = header
        info.n_columns = len(header) if header else None
        if meta:
            info.metadata = meta
        if stem_suffix in ("", ".out", ".data") and len(header) < 2 and rows:
            # Extensionless file that is not clearly tabular after all
            info.kind = "unknown"
            return info
        info.n_lines = _count_lines(path)
        info.n_records = max(0, info.n_lines - 1)
        if info.kind == "numeric_matrix":
            info.metadata["matrix_shape"] = [info.n_records, max(0, len(header) - 1)]
        if info.n_records > MAX_TABLE_ROWS:
            info.notes.append(
                f"Table has {info.n_records:,} rows; analysis will cap at {MAX_TABLE_ROWS:,} rows."
            )
        return info

    if stem_suffix == ".bam":
        info.kind = "bam"
        info.notes.append("BAM requires samtools/bcftools for full alignment parsing; summary QC only.")
    return info


def is_internal_upload_path(rel_path: str) -> bool:
    """True for tool-generated metadata files that must never be treated as user data."""
    rel = rel_path.replace("\\", "/").lstrip("/")
    parts = [p for p in rel.split("/") if p]
    if not parts:
        return True
    if any(p.startswith(".") for p in parts):
        return True
    if parts[0] == "__MACOSX":
        return True
    if rel in ("manifest.json", "inputs/manifest.json"):
        return True
    return False


def build_manifest(run_dir: Path, uploaded_files: list[tuple[str, Path]],
                   persist: bool = True) -> dict[str, Any]:
    """Inspect uploaded files and (optionally) write manifest.json files."""
    files: list[FileInfo] = []
    for rel_path, abs_path in uploaded_files:
        if is_internal_upload_path(rel_path):
            continue
        try:
            files.append(sniff_file(abs_path, rel_path))
        except Exception as exc:  # noqa: BLE001 - a broken file should not kill ingestion
            try:
                size = abs_path.stat().st_size
                digest = sha256_file(abs_path)
            except OSError:
                size, digest = 0, ""
            files.append(
                FileInfo(
                    name=Path(rel_path).name,
                    rel_path=rel_path.replace("\\", "/"),
                    size_bytes=size,
                    sha256=digest,
                    kind="unreadable",
                    notes=[f"Sniffing failed: {exc}"],
                )
            )
    detected_kinds = sorted({f.kind for f in files})
    manifest = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "n_files": len(files),
        "total_bytes": sum(f.size_bytes for f in files),
        "detected_kinds": detected_kinds,
        "files": [f.to_dict() for f in files],
    }
    if persist:
        payload = json.dumps(manifest, indent=2, ensure_ascii=False)
        inputs_dir = run_dir / "inputs"
        inputs_dir.mkdir(parents=True, exist_ok=True)
        (inputs_dir / "manifest.json").write_text(payload, encoding="utf-8")
        (run_dir / "manifest.json").write_text(payload, encoding="utf-8")
    return manifest
