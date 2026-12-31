"""Streaming parsers for common bioinformatics file formats."""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
from typing import Any, Iterator

import pandas as pd

from app.config import MAX_FASTQ_READS, MAX_TABLE_ROWS
from app.core.textio import detect_compression, open_text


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


def iter_fastq(path: Path, max_reads: int | None = None,
               stats: dict[str, int] | None = None,
               strict: bool = False) -> Iterator[tuple[str, str, str]]:
    """Yield (header, sequence, quality) tuples; tolerant of real-world FASTQ quirks.

    Handles CRLF, blank lines between records, wrapped (multi-line) sequences and
    qualities, a repeated header on the '+' line, and truncated final records
    (skipped instead of raising). Malformed content only raises in ``strict``
    mode or when the file clearly is not FASTQ at all. Counters are written to
    ``stats`` when provided: ``truncated_records``, ``malformed_records``,
    ``skipped_lines``.
    """
    limit = max_reads or MAX_FASTQ_READS
    counters = stats if stats is not None else {}
    counters.setdefault("truncated_records", 0)
    counters.setdefault("malformed_records", 0)
    counters.setdefault("skipped_lines", 0)
    count = 0
    with open_text(path) as handle:
        def nonempty() -> Iterator[str]:
            for raw in handle:
                stripped = raw.rstrip("\r\n").strip()
                if stripped:
                    yield stripped

        lines = nonempty()
        pending: str | None = None
        while count < limit:
            header = pending if pending is not None else next(lines, None)
            pending = None
            if header is None:
                break
            if not header.startswith("@"):
                counters["skipped_lines"] += 1
                if strict:
                    raise ValueError(f"Malformed FASTQ header near read {count + 1} in {path.name}")
                continue

            seq_parts: list[str] = []
            seq_len = 0
            plus_found = False
            next_header: str | None = None
            too_long = False
            for line in lines:
                if line.startswith("+"):
                    plus_found = True
                    break
                if line.startswith("@"):
                    # Header where sequence was expected: the previous record was
                    # empty/malformed. Resynchronise on this header.
                    next_header = line
                    break
                seq_parts.append(line)
                seq_len += len(line)
                if seq_len > 5_000_000 or len(seq_parts) > 2000:
                    too_long = True
                    break
            if too_long:
                raise ValueError(f"'{path.name}' does not look like FASTQ (sequence too long / missing '+' line)")
            if next_header is not None:
                counters["malformed_records"] += 1
                pending = next_header
                continue
            if not plus_found:
                counters["truncated_records"] += 1
                break
            seq = "".join(seq_parts)
            if not seq:
                counters["skipped_lines"] += 1
                continue

            first_qual = next(lines, None)
            if first_qual is None:
                counters["truncated_records"] += 1
                break
            qual_parts = [first_qual]
            qual_len = len(first_qual)
            if qual_len < len(seq):
                for line in lines:
                    qual_parts.append(line)
                    qual_len += len(line)
                    if qual_len >= len(seq):
                        break
            qual = "".join(qual_parts)
            if len(qual) < len(seq):
                counters["truncated_records"] += 1
                break
            yield header[1:], seq, qual[: len(seq)]
            count += 1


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
    """Read CSV/TSV/Excel/JSON/compressed tables defensively."""
    path = Path(path)
    lowered = path.name.lower()
    suffix = path.suffix.lower()
    if suffix in (".xlsx", ".xls"):
        try:
            return pd.read_excel(path, nrows=nrows)
        except ImportError as exc:
            raise ValueError(
                "Excel support requires the 'openpyxl' package (pip install openpyxl); "
                "alternatively export the sheet to CSV/TSV and re-upload."
            ) from exc

    compression = detect_compression(path)

    def _strip_comp_suffix(name: str) -> str:
        for comp_sfx in (".gz", ".bz2", ".xz"):
            if name.endswith(comp_sfx):
                return name[: -len(comp_sfx)]
        return name

    logical = _strip_comp_suffix(lowered) if compression else lowered
    if logical.endswith(".json"):
        try:
            return pd.read_json(path, compression=compression)
        except (ValueError, TypeError):
            with open_text(path) as handle:
                payload = json.load(handle)
            if isinstance(payload, list):
                return pd.json_normalize(payload)
            if isinstance(payload, dict):
                for value in payload.values():
                    if isinstance(value, list) and value:
                        return pd.json_normalize(value)
            raise ValueError("JSON file does not contain a tabular structure")
    if logical.endswith(".jsonl"):
        return pd.read_json(path, lines=True, compression=compression)

    sep = delimiter
    if sep is None:
        with open_text(path) as handle:
            head = handle.readline()
        if "\t" in head:
            sep = "\t"
        elif ";" in head and head.count(";") >= head.count(","):
            sep = ";"
        elif "|" in head and head.count("|") > head.count(","):
            sep = "|"
        else:
            sep = ","
    max_rows = nrows or MAX_TABLE_ROWS
    try:
        return pd.read_csv(path, sep=sep, nrows=max_rows, comment="#", low_memory=False,
                           compression=compression, on_bad_lines="skip")
    except (pd.errors.ParserError, pd.errors.EmptyDataError, ValueError):
        return pd.read_csv(path, sep=None, engine="python", nrows=max_rows, comment="#",
                           compression=compression, on_bad_lines="skip")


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
