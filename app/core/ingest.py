"""File ingestion, content sniffing and dataset manifest construction."""
from __future__ import annotations

import gzip
import hashlib
import json
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from app.config import MAX_FASTQ_READS, MAX_TABLE_ROWS

COMPRESSION_SUFFIXES = {".gz", ".bz2", ".xz", ".zip"}
TEXT_EXTENSIONS = {
    ".txt", ".csv", ".tsv", ".tab", ".json", ".jsonl", ".md", ".xml",
    ".sam", ".vcf", ".bed", ".gff", ".gff3", ".gtf", ".fa", ".fasta",
    ".fna", ".faa", ".ffn", ".frn", ".fq", ".fastq", ".fab", ". motifs",
}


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


def _open_text(path: Path):
    """Open plain or gzipped text transparently with forgiving encoding."""
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8-sig", errors="replace")


def _iter_lines(path: Path, limit: int | None = None):
    with _open_text(path) as handle:
        for idx, line in enumerate(handle):
            if limit is not None and idx >= limit:
                break
            yield line.rstrip("\r\n")


def _guess_delimiter(header_line: str) -> str:
    if header_line.count("\t") >= 1:
        return "\t"
    if header_line.count(",") >= 2:
        return ","
    if header_line.count(";") >= 2:
        return ";"
    return ","


def _sniff_sequence(lines: list[str]) -> str | None:
    """Distinguish FASTA / FASTQ / VCF / BED / GTF / GFF based on prefixes."""
    joined = "\n".join(lines[:8])
    if not joined.strip():
        return None
    first = lines[0].strip() if lines else ""
    if first.startswith("@") and len(lines) > 2 and lines[2].strip().startswith("+"):
        return "fastq"
    if first.startswith(">"):
        return "fasta"
    if joined.startswith("##fileformat=VCF") or (
        first.startswith("#CHROM") and "\t" in first and "POS" in first
    ):
        return "vcf"
    if first.startswith("##gff-version") or (
        "\t" in first and len(first.split("\t")) >= 9 and first.split("\t")[2] in
        {"gene", "exon", "CDS", "mRNA", "transcript", "region"}
    ):
        return "gff"
    if first.startswith("track") or first.startswith("browser") or (
        "\t" in first and len(first.split("\t")) >= 3 and first.split("\t")[0].lower().startswith("chr")
    ):
        return "bed"
    if any(line.startswith("@HD") or line.startswith("@SQ") for line in lines[:20]):
        return "sam"
    return None


def _looks_like_matrix(header: list[str], second_line: str) -> tuple[bool, str]:
    """Detect numeric expression/abundance matrices with identifier + sample columns."""
    if len(header) < 3:
        return False, ""
    cells = second_line.split("\t") if "\t" in second_line else second_line.split(",")
    numeric = 0
    for cell in cells[1:]:
        try:
            float(cell.strip())
            numeric += 1
        except ValueError:
            pass
    if numeric >= max(2, int(0.6 * (len(cells) - 1))):
        return True, "numeric_matrix"
    return False, "table"


def _count_lines(path: Path) -> int:
    count = 0
    with _open_text(path) as handle:
        for _ in handle:
            count += 1
    return count


def _count_fastq_reads(path: Path, cap: int | None = None) -> int:
    limit = (cap or MAX_FASTQ_READS) * 4
    count = 0
    with _open_text(path) as handle:
        while True:
            chunk = [handle.readline() for _ in range(4)]
            if not chunk[0]:
                break
            count += 1
            if cap and count >= cap:
                break
            if limit and count * 4 >= limit:
                break
    return count


def _count_fasta_records(path: Path) -> int:
    count = 0
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                count += 1
    return count


def sniff_file(path: Path, rel_path: str | None = None) -> FileInfo:
    """Inspect a single uploaded file and classify it."""
    rel_path = rel_path or path.name
    suffix = path.suffix.lower()
    compression = "gzip" if suffix == ".gz" else None
    stem_suffix = Path(path.name[:-3]).suffix.lower() if compression else suffix
    sample = list(_iter_lines(path, limit=30))
    header_line = ""
    for line in sample:
        if line.strip():
            header_line = line
            break
    delimiter = _guess_delimiter(header_line) if header_line else None
    seq_kind = _sniff_sequence(sample)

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

    if seq_kind:
        info.kind = seq_kind
        if seq_kind in ("fastq", "fasta", "vcf", "gff", "bed", "sam"):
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
        elif seq_kind == "vcf":
            info.n_records = sum(1 for ln in _iter_lines(path) if ln and not ln.startswith("#"))
        elif seq_kind == "gff":
            info.n_records = sum(1 for ln in _iter_lines(path) if ln and not ln.startswith("#"))
        return info

    if stem_suffix in (".csv", ".tsv", ".tab", ".txt", ".xlsx", ".xls", ".json"):
        if stem_suffix in (".csv", ".tsv", ".tab", ".txt"):
            header = [c.strip() for c in header_line.split(delimiter or ",")]
            info.header = header
            info.n_columns = len(header)
            second = sample[1] if len(sample) > 1 else ""
            is_matrix, kind = _looks_like_matrix(header, second)
            info.kind = kind
            info.n_lines = _count_lines(path)
            info.n_records = max(0, info.n_lines - 1)
            if info.n_records > MAX_TABLE_ROWS:
                info.notes.append(
                    f"Table has {info.n_records:,} rows; analysis will cap at {MAX_TABLE_ROWS:,} rows."
                )
            if is_matrix:
                info.metadata["matrix_shape"] = [info.n_records, max(0, len(header) - 1)]
                info.metadata["candidate_sample_columns"] = header[1: min(len(header), 13)]
            return info
        info.kind = stem_suffix.lstrip(".")
        info.n_lines = _count_lines(path)
        return info

    if stem_suffix == ".bam":
        info.kind = "bam"
        info.notes.append("BAM requires samtools/bcftools for full alignment parsing; summary QC only.")
    return info


def build_manifest(run_dir: Path, uploaded_files: list[tuple[str, Path]]) -> dict[str, Any]:
    """Inspect all uploaded files and write manifest.json inside the run directory."""
    files: list[FileInfo] = []
    for rel_path, abs_path in uploaded_files:
        try:
            files.append(sniff_file(abs_path, rel_path))
        except Exception as exc:  # noqa: BLE001 - a broken file should not kill ingestion
            files.append(
                FileInfo(
                    name=Path(rel_path).name,
                    rel_path=rel_path.replace("\\", "/"),
                    size_bytes=abs_path.stat().st_size,
                    sha256=sha256_file(abs_path),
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
    payload = json.dumps(manifest, indent=2, ensure_ascii=False)
    inputs_dir = run_dir / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    (inputs_dir / "manifest.json").write_text(payload, encoding="utf-8")
    (run_dir / "manifest.json").write_text(payload, encoding="utf-8")
    return manifest
