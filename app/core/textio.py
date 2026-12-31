"""Compression-aware text I/O shared by file sniffing and parsers.

Compression is detected from magic bytes rather than filename suffixes, so a
gzipped FASTQ named ``reads.fq`` (or a plain file wrongly named ``.gz``) is
still read correctly — a common source of upload-format errors.
"""
from __future__ import annotations

import bz2
import gzip
import lzma
from pathlib import Path

_MAGICS: tuple[tuple[bytes, str], ...] = (
    (b"\x1f\x8b", "gzip"),
    (b"BZh", "bz2"),
    (b"\xfd7zXZ\x00", "xz"),
)


def detect_compression(path: Path) -> str | None:
    """Return 'gzip' | 'bz2' | 'xz' for a compressed file, else None."""
    try:
        with Path(path).open("rb") as handle:
            head = handle.read(8)
    except OSError:
        return None
    for magic, label in _MAGICS:
        if head.startswith(magic):
            return label
    return None


def open_text(path: Path):
    """Open plain or compressed text transparently with forgiving decoding."""
    compression = detect_compression(path)
    if compression == "gzip":
        return gzip.open(path, "rt", encoding="utf-8-sig", errors="replace")
    if compression == "bz2":
        return bz2.open(path, "rt", encoding="utf-8-sig", errors="replace")
    if compression == "xz":
        return lzma.open(path, "rt", encoding="utf-8-sig", errors="replace")
    return Path(path).open("r", encoding="utf-8-sig", errors="replace")


def strip_compression_suffix(name: str) -> str:
    """Lower-case a filename with any trailing .gz/.bz2/.xz removed."""
    lowered = name.lower()
    for suffix in (".gz", ".bz2", ".xz"):
        if lowered.endswith(suffix):
            return lowered[: -len(suffix)]
    return lowered
