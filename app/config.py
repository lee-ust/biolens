"""Central configuration for BioLens — local AI-assisted bioinformatics workbench."""
from __future__ import annotations

import os
import shutil
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
APP_DIR = BASE_DIR / "app"
DATA_DIR = Path(os.environ.get("BIOLENS_DATA_DIR", BASE_DIR / "data"))
RUNS_DIR = DATA_DIR / "runs"
UPLOADS_DIR = DATA_DIR / "uploads"
STATIC_DIR = APP_DIR / "static"
TEMPLATES_DIR = APP_DIR / "templates"
PIPELINE_DIR = APP_DIR / "pipeline"
EXAMPLE_DIR = BASE_DIR / "examples"


def ensure_dirs() -> None:
    for directory in (DATA_DIR, RUNS_DIR, UPLOADS_DIR):
        directory.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Ollama / LLM settings
# ---------------------------------------------------------------------------
OLLAMA_HOST = os.environ.get("OLLAMA_HOST", "http://127.0.0.1:11434")
OLLAMA_MODEL = os.environ.get("BIOLENS_OLLAMA_MODEL", "qwen3.5:4b")
LLM_PASSSES = int(os.environ.get("BIOLENS_LLM_PASSES", "3"))
LLM_TIMEOUT = int(os.environ.get("BIOLENS_LLM_TIMEOUT", "180"))
LLM_TEMPERATURE = float(os.environ.get("BIOLENS_LLM_TEMPERATURE", "0.35"))
LLM_MAX_TOKENS = int(os.environ.get("BIOLENS_LLM_MAX_TOKENS", "1500"))

# Safety caps: protect the local workstation from pathological uploads.
# 4 GB default accommodates real sequencing files (a 2M-read FASTQ is ~600 MB).
MAX_UPLOAD_BYTES = int(os.environ.get("BIOLENS_MAX_UPLOAD_BYTES", str(4 * 1024 ** 3)))
MAX_ARCHIVE_BYTES = int(os.environ.get("BIOLENS_MAX_ARCHIVE_BYTES", str(8 * 1024 ** 3)))
MAX_ARCHIVE_MEMBERS = int(os.environ.get("BIOLENS_MAX_ARCHIVE_MEMBERS", "5000"))
MAX_FILES_PER_RUN = int(os.environ.get("BIOLENS_MAX_FILES", "400"))
MAX_FASTQ_READS = int(os.environ.get("BIOLENS_MAX_FASTQ_READS", "100000"))
MAX_TABLE_ROWS = int(os.environ.get("BIOLENS_MAX_TABLE_ROWS", "200000"))
MATPLOTLIB_DPI = int(os.environ.get("BIOLENS_PLOT_DPI", "130"))


def find_executable(name: str) -> str | None:
    """Return an absolute path to a CLI executable or None."""
    return shutil.which(name)


def snakemake_executable() -> str | None:
    """Locate snakemake CLI, preferring this project's virtualenv."""
    for venv_name in (".venv", ".venv-sm2", ".venv-sm"):
        win = BASE_DIR / venv_name / "Scripts" / "snakemake.exe"
        if win.exists():
            return str(win)
        unix = BASE_DIR / venv_name / "bin" / "snakemake"
        if unix.exists():
            return str(unix)
    return find_executable("snakemake")


def rscript_executable() -> str | None:
    """Locate Rscript (PATH first, then standard Windows install locations)."""
    found = find_executable("Rscript")
    if found:
        return found
    candidates = sorted(Path("C:/Program Files/R").glob("R-*/bin/Rscript.exe"), reverse=True)
    return str(candidates[0]) if candidates else None


def tool_inventory() -> dict[str, str | None]:
    """Report runtime dependencies for the UI and reproducibility records."""
    return {
        "python": "python",
        "snakemake": snakemake_executable(),
        "Rscript": rscript_executable(),
        "ollama": find_executable("ollama"),
    }
