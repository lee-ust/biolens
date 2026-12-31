"""Streaming parsers for common bioinformatics file formats."""
from __future__ import annotations

import gzip
from collections import Counter
from pathlib import Path
from typing import Any, Iterator

import pandas as pd

from app.config import MAX_FASTQ_READS, MAX_TABLE_ROWS


def resolve_input(run_dir: Path, file_info: dict[str, Any]) -> Path:
    """Locate a staged input file regardless of manifest rel_path prefix."""
    rel = str(file_info.get("rel_path", "")).replace("\\", "/").lstrip("/")
    candidates = [
        run_dir / "inputs" / rel,
        run_dir / rel,
        run_dir / "inputs" / Path(rel).name,
    ]
    if rel.startswith("inputs/"):
        candidates.insert(0, run_dir / rel)
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    abs_path = str(file_info.get("abs_path") or "")
    if abs_path and Path(abs_path).is_file():
        return Path(abs_path)
    raise FileNotFoundError(f"Staged input not found for {rel} in {run_dir}")


def open_text(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8-sig", errors="replace")


def iter_fasta(path: Path) -> Iterator[tuple[str, str]]:
    name, chunks = None, []
    with open_text(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0] if line[1:].strip() else "unnamed"
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def iter_fastq(path: Path, max_reads: int | None = None) -> Iterator[tuple[str, str, str]]:
    """Yield (header, sequence, quality) tuples; stops at max_reads."""
    limit = max_reads or MAX_FASTQ_READS
    count = 0
    with open_text(path) as handle:
        while count < limit:
            header = handle.readline().rstrip("\r\n")
            if not header:
                break
            seq = handle.readline().strip()
            plus = handle.readline().rstrip("\r\n")
            qual = handle.readline().strip()
            if not plus.startswith("+"):
                raise ValueError(f"Malformed FASTQ record near read {count + 1} in {path.name}")
            count += 1
            yield header[1:] if header.startswith("@") else header, seq, qual


def iter_vcf(path: Path) -> tuple[list[str], Iterator[list[str]]]:
    """Return (header lines, iterator over variant record fields)."""
    handle = open_text(path)
    headers: list[str] = []
    for line in handle:
        if line.startswith("#"):
            headers.append(line.rstrip("\r\n"))
        else:
            break

    def records() -> Iterator[list[str]]:
        yield from (ln.rstrip("\r\n").split("\t") for ln in handle if ln.strip())
        handle.close()

    return headers, records()


def read_delimited(path: Path, delimiter: str | None = None, nrows: int | None = None) -> pd.DataFrame:
    """Read CSV/TSV/Excel/JSON table defensively."""
    suffix = path.suffix.lower()
    if suffix in (".xlsx", ".xls"):
        return pd.read_excel(path, nrows=nrows)
    if suffix == ".json":
        return pd.read_json(path)
    if suffix == ".jsonl":
        return pd.read_json(path, lines=True)
    sep = delimiter
    if sep is None:
        head = ""
        with open_text(path) as handle:
            head = handle.readline()
        sep = "\t" if head.count("\t") >= head.count(",") else ","
    return pd.read_csv(path, sep=sep, nrows=nrows or MAX_TABLE_ROWS, comment="#", low_memory=False)


def read_count_matrix(path: Path, delimiter: str | None = None) -> tuple[pd.DataFrame, str]:
    """Read a feature-by-sample numeric matrix; return (DataFrame, feature column name)."""
    df = read_delimited(path, delimiter)
    if df.empty:
        raise ValueError("Count/abundance matrix is empty")
    df = df.dropna(how="all").dropna(axis=1, how="all")
    # First column is usually gene / ASV / feature identifier
    id_col = df.columns[0]
    df[id_col] = df[id_col].astype(str)
    numeric_cols = []
    for col in df.columns[1:]:
        converted = pd.to_numeric(df[col], errors="coerce")
        if converted.notna().mean() >= 0.5:
            df[col] = converted.fillna(0.0)
            numeric_cols.append(col)
        else:
            df = df.drop(columns=[col])
    if len(numeric_cols) < 2:
        raise ValueError("Need at least 2 numeric sample columns in the matrix")
    df = df.set_index(id_col)
    df.index.name = id_col
    df = df[~df.index.duplicated(keep="first")]
    return df, str(id_col)


def parse_metadata(metadata_path: Path | None) -> pd.DataFrame | None:
    """Parse an optional sample metadata sheet (CSV/TSV/Excel)."""
    if metadata_path is None or not metadata_path.exists():
        return None
    df = read_delimited(metadata_path)
    if df.empty:
        return None
    first = df.columns[0]
    df = df.set_index(df[first].astype(str))
    df.index.name = first
    return df


def infer_groups(column_names: list[str], metadata: pd.DataFrame | None = None) -> dict[str, str]:
    """Infer sample -> group mapping from metadata or sample name prefixes."""
    if metadata is not None:
        for col in ("group", "condition", "treatment", "phenotype", "class", "disease", "genotype"):
            matches = [c for c in metadata.columns if c.lower() == col]
            if matches:
                grp_col = matches[0]
                return {
                    str(s): str(metadata.loc[s, grp_col])
                    for s in column_names
                    if s in metadata.index and pd.notna(metadata.loc[s, grp_col])
                }
    groups: dict[str, str] = {}
    for name in column_names:
        token = name.replace("-", "_").split("_")[0]
        groups[name] = token if any(ch.isalpha() for ch in token) else "all"
    return groups


def sequence_composition(seq: str) -> dict[str, int]:
    counts = Counter(seq.upper())
    return {
        "A": counts.get("A", 0),
        "C": counts.get("C", 0),
        "G": counts.get("G", 0),
        "T": counts.get("T", 0),
        "U": counts.get("U", 0),
        "N": counts.get("N", 0),
        "other": sum(v for k, v in counts.items() if k not in "ACGTUN"),
        "length": len(seq),
    }
