"""Safe expansion of uploaded .zip / .tar archives containing data files.

Extraction is bounded (member count, total uncompressed bytes, path depth),
rejects traversal/symlink entries, skips nested archives and macOS metadata,
and never raises for corrupt or truncated archives — callers get a note instead.
"""
from __future__ import annotations

import re
import shutil
import tarfile
import zipfile
from pathlib import Path
from typing import Any

from app.config import MAX_ARCHIVE_BYTES, MAX_ARCHIVE_MEMBERS

_ARCHIVE_SUFFIXES = (".tar.gz", ".tar.bz2", ".tar.xz", ".tar", ".tgz", ".tbz2", ".txz", ".zip")
_NESTED_ARCHIVE_SUFFIXES = _ARCHIVE_SUFFIXES + (".gz", ".bz2", ".xz", ".rar", ".7z")


class _ArchiveLimitError(Exception):
    pass


def is_archive_name(name: str) -> bool:
    lowered = name.lower()
    return any(lowered.endswith(sfx) for sfx in _ARCHIVE_SUFFIXES)


def _archive_stem(name: str) -> str:
    lowered = name.lower()
    for sfx in _ARCHIVE_SUFFIXES:
        if lowered.endswith(sfx):
            return name[: -len(sfx)] or "archive"
    return Path(name).stem or "archive"


def _safe_member_name(name: str) -> str | None:
    """Normalise an archive member path or return None when it is unsafe."""
    cleaned = name.replace("\\", "/")
    if cleaned.startswith("/") or re.match(r"^[A-Za-z]:", cleaned):
        return None
    parts = [p for p in cleaned.split("/") if p not in ("", ".")]
    if not parts or any(p == ".." for p in parts) or len(parts) > 10:
        return None
    if any(p.startswith(".") for p in parts):
        return None
    if parts[0] == "__MACOSX":
        return None
    return "/".join(parts)


def _is_nested_archive(member: str) -> bool:
    lowered = member.lower()
    return any(lowered.endswith(sfx) for sfx in _NESTED_ARCHIVE_SUFFIXES)


def _unique_dir(parent: Path, stem: str) -> Path:
    candidate = parent / f"{stem}_extracted"
    counter = 2
    while candidate.exists():
        candidate = parent / f"{stem}_extracted_{counter}"
        counter += 1
    candidate.mkdir(parents=True, exist_ok=True)
    return candidate


def _cleanup(path: Path) -> None:
    try:
        if path.is_dir():
            shutil.rmtree(path, ignore_errors=True)
        elif path.exists():
            path.unlink()
    except BaseException:  # noqa: BLE001 - cleanup must never mask the original error
        pass


def _extract_zip(path: Path, target_dir: Path, max_bytes: int, max_members: int,
                 notes: list[str]) -> list[Path]:
    extracted: list[Path] = []
    total = 0
    with zipfile.ZipFile(path) as archive:
        for info in archive.infolist():
            if info.is_dir():
                continue
            member = _safe_member_name(info.filename)
            if member is None:
                continue
            if _is_nested_archive(member):
                notes.append(f"Skipped nested archive '{Path(member).name}' inside '{path.name}'.")
                continue
            if len(extracted) >= max_members:
                raise _ArchiveLimitError(f"more than {max_members:,} files")
            target = target_dir / member
            target.parent.mkdir(parents=True, exist_ok=True)
            written = 0
            with archive.open(info) as src, target.open("wb") as dst:
                while True:
                    chunk = src.read(1 << 20)
                    if not chunk:
                        break
                    written += len(chunk)
                    total += len(chunk)
                    if total > max_bytes:
                        raise _ArchiveLimitError(f"uncompressed size exceeds {max_bytes // (1024 ** 2):,} MB")
                    dst.write(chunk)
            if written == 0:
                _cleanup(target)
                continue
            extracted.append(target)
    return extracted


def _extract_tar(path: Path, target_dir: Path, max_bytes: int, max_members: int,
                 notes: list[str]) -> list[Path]:
    extracted: list[Path] = []
    total = 0
    with tarfile.open(path, "r:*") as archive:
        for member in archive:
            if not member.isfile():
                continue
            safe = _safe_member_name(member.name)
            if safe is None:
                continue
            if _is_nested_archive(safe):
                notes.append(f"Skipped nested archive '{Path(safe).name}' inside '{path.name}'.")
                continue
            if len(extracted) >= max_members:
                raise _ArchiveLimitError(f"more than {max_members:,} files")
            if member.size > max_bytes or total + member.size > max_bytes:
                raise _ArchiveLimitError(f"uncompressed size exceeds {max_bytes // (1024 ** 2):,} MB")
            stream = archive.extractfile(member)
            if stream is None:
                continue
            target = target_dir / safe
            target.parent.mkdir(parents=True, exist_ok=True)
            with stream, target.open("wb") as dst:
                while True:
                    chunk = stream.read(1 << 20)
                    if not chunk:
                        break
                    total += len(chunk)
                    if total > max_bytes:
                        raise _ArchiveLimitError(f"uncompressed size exceeds {max_bytes // (1024 ** 2):,} MB")
                    dst.write(chunk)
            extracted.append(target)
    return extracted


def expand_archives(files: list[tuple[str, Path]], dest_root: Path,
                    max_bytes: int = MAX_ARCHIVE_BYTES,
                    max_members: int = MAX_ARCHIVE_MEMBERS) -> tuple[list[tuple[str, Path]], list[str]]:
    """Expand supported archives into ``dest_root``.

    Returns ``(new_files, notes)``. Successfully expanded archives are replaced
    by their extracted files (relative to ``dest_root``) and removed from disk;
    corrupt/truncated archives are kept in place so sniffing can report them.
    """
    dest_root = Path(dest_root)
    notes: list[str] = []
    result: list[tuple[str, Path]] = []
    for rel_name, path in files:
        if not is_archive_name(path.name) or not path.is_file():
            result.append((rel_name, path))
            continue
        stem = _archive_stem(path.name)
        try:
            target_dir = _unique_dir(dest_root, stem)
        except OSError as exc:
            notes.append(f"Could not create an extraction directory for '{path.name}': {exc}")
            result.append((rel_name, path))
            continue
        try:
            if path.name.lower().endswith(".zip"):
                extracted = _extract_zip(path, target_dir, max_bytes, max_members, notes)
            else:
                extracted = _extract_tar(path, target_dir, max_bytes, max_members, notes)
            if not extracted:
                raise ValueError("archive contains no usable files")
        except Exception as exc:  # noqa: BLE001 - corrupt/truncated archive is a note, not a crash
            _cleanup(target_dir)
            friendly = _friendly_archive_error(exc, path.name)
            notes.append(friendly)
            result.append((rel_name, path))
            continue
        for item in extracted:
            result.append((str(item.relative_to(dest_root)).replace("\\", "/"), item))
        notes.append(f"Expanded '{path.name}' into {len(extracted)} file(s).")
        _cleanup(path)
    return result, notes


def _friendly_archive_error(exc: Exception, name: str) -> str:
    text = str(exc)
    if isinstance(exc, _ArchiveLimitError):
        return f"Archive '{name}' was not expanded: {text}. Split it into smaller archives."
    lowered = text.lower()
    if any(tok in lowered for tok in ("badzip", "not a zip", "truncated", "eof", "corrupt", "invalid", "unexpected end", "no usable files")):
        return (
            f"Archive '{name}' appears truncated or corrupt and could not be opened. "
            "Upload the complete archive or its extracted files."
        )
    return f"Archive '{name}' could not be expanded: {text[:160]}"
