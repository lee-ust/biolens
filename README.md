# ◈ BioLens — Local AI-Assisted Bioinformatics Workbench

[![CI](https://github.com/lee-ust/biolens/actions/workflows/ci.yml/badge.svg)](https://github.com/lee-ust/biolens/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/downloads/)
[![Tests](https://img.shields.io/badge/tests-41%20passing-brightgreen.svg)](#testing)

Upload sequencing files or omics tables → BioLens detects the data type, consults a local **Qwen 4B** model via Ollama to choose and interpret the analysis, runs a **Snakemake** pipeline (Python + R + scientific statistics), and produces a **comprehensive interactive report with figures, numbers, QC verdicts, prioritized next steps, and one-click PDF download**.

Everything runs **locally**. No sequencing data leaves your machine.

**Jump to:** [Quick Start](#quick-start) · [Workflows](#workflows) · [File Detection & Robustness](#file-detection--robustness) · [How the Local 4B Model Is Used Safely](#how-the-local-4b-model-is-used-safely) · [API](#api-overview) · [Testing](#testing) · [Troubleshooting](docs/TROUBLESHOOTING.md) · [Contributing](#contributing)

---

## Features

| Capability | Details |
|---|---|
| **Universal upload** | FASTQ / FASTA / VCF / CSV / TSV / Excel / JSON / GFF / BED / SAM — plain, gzip/bzip2/xz-compressed (detected by magic bytes, extension optional), or inside `.zip` / `.tar.gz` / `.tgz` archives that are expanded automatically; drag-and-drop, conservative content sniffing, SHA-256 provenance |
| **6 analysis workflows** | RNA-seq differential expression, FASTQ read QC, DNA-seq VCF variant analysis, 16S/ITS microbiome profiling, genome/assembly QC, generic tabular EDA. Multiple workflows can run in a single combined run. |
| **AI decision support** | Local Qwen 4B via Ollama plans workflows and writes grounded interpretation with **3-pass self-consistency + synthesis** (trading time for accuracy on a small model), QC verdict guardrails, and interactive Q&A about your results |
| **Real pipeline engine** | Snakemake DAG (`ingest → plan → analyze → interpret → report`) with per-rule CLI steps, live progress, logs and transparent direct-execution fallback |
| **Python + R stats** | DESeq-style median-of-ratios size factors, negative-binomial GLM Wald tests / Welch t-tests, BH FDR, PCA, PCoA, alpha/beta diversity, N50/L50, Ti/Tv; optional independent **R** `t.test` / `p.adjust` / `prcomp` cross-validation |
| **Comprehensive report** | KPI cards, QC flags, publication-grade charts, searchable tables, CSV/ZIP exports, standalone HTML and **print-ready PDF** (ReportLab) |
| **Bioinformatics-themed UI** | DNA-helix branding, nucleotide base accents, stepper, live DAG & stage timeline, configurable LLM passes/model, report preview, figure lightbox, workflow catalog, searchable run history, mobile navigation, AI chat drawer |

---

## Quick Start

### 1. Get the code & install dependencies

Python **3.11–3.13** is recommended (Snakemake wheels are readily available). On Python 3.14 + Windows, see [Troubleshooting](docs/TROUBLESHOOTING.md) for installing Snakemake in a small helper venv.

```bash
git clone https://github.com/lee-ust/biolens.git
cd biolens

python -m venv .venv
# Windows
.venv\Scripts\activate
# Linux / macOS
source .venv/bin/activate

pip install -r requirements.txt
```

Alternatively `pip install .` installs BioLens as a package with a `biolens` console command (the `start.bat` launcher still expects the clone + `.venv` layout above).

Optional but recommended:
- **Ollama + Qwen 4B**: `ollama pull qwen3.5:4b` (or any local Qwen model). The app auto-detects the best available Qwen model.
- **R 4.x** with `jsonlite` (and optionally `ggplot2`): enables independent R statistical cross-validation. If missing, the Python pipeline continues normally.

### 2. Start the web UI

**Windows (recommended): double-click `start.bat`** (or run `start.bat --port 9000`). It calls
`.venv\Scripts\python.exe` explicitly, sets up a project-local temp/cache directory, starts the
server and opens the browser automatically once `/api/health` responds. Extra arguments such as
`--port` or `--host` are forwarded to `run.py`. On first use, if `.venv` is missing, the script
creates it and installs `requirements.txt` for you.

Do **not** launch with a bare `python run.py` unless the venv is activated: a system Python on
PATH has none of the required packages and fails with `ModuleNotFoundError: No module named 'uvicorn'`.

```bash
# Manual / Linux / macOS
.venv\Scripts\python.exe run.py       # Windows, or: source .venv/bin/activate && python run.py
```

Open **http://127.0.0.1:8765**. Choose a demo dataset (**Multi-omics**, **RNA-seq**, or **16S microbiome**) and click **▶ Run Demo** to watch the complete pipeline end-to-end. In the workflow plan step you can toggle the local LLM, select any installed Ollama model, and choose 1/3/5 self-consistency passes to trade analysis time for accuracy.

### 3. Or run a full analysis from the command line

```bash
# Generate sample data
python -m examples.generate_demo --kind multi

# Run the Snakemake pipeline directly on a staged run directory
python -m app.pipeline.cli_step run --run-dir data/runs/my_run
```

### Configuration (environment variables)

| Variable | Default | Purpose |
|---|---|---|
| `OLLAMA_HOST` | `http://127.0.0.1:11434` | Ollama API endpoint |
| `BIOLENS_OLLAMA_MODEL` | `qwen3.5:4b` | Preferred model (auto-falls back to any installed Qwen) |
| `BIOLENS_LLM_PASSES` | `3` | Independent LLM passes for self-consistency |
| `BIOLENS_LLM_TIMEOUT` | `180` | Seconds per Ollama request |
| `BIOLENS_MAX_UPLOAD_BYTES` | `4294967296` | Upload size cap (4 GB) |
| `BIOLENS_MAX_ARCHIVE_BYTES` | `8589934592` | Max total bytes extracted from uploaded archives (8 GB) |
| `BIOLENS_MAX_ARCHIVE_MEMBERS` | `5000` | Max number of files extracted from uploaded archives |
| `BIOLENS_MAX_FASTQ_READS` | `100000` | Reads streamed per FASTQ file for QC |
| `BIOLENS_DATA_DIR` | `./data` | Where runs and uploads are stored |
| `BIOLENS_HOST` / `BIOLENS_PORT` | `127.0.0.1` / `8765` | Web server bind address |

---

## Workflows

| Workflow ID | Input | What it computes |
|---|---|---|
| `rnaseq_de` | Gene × sample count matrix (+ optional metadata) | Median-of-ratios size factors, CPM/log2 normalization, library-size CV, sample correlation heatmap, PCA, NB-GLM or Welch DE test, BH FDR, volcano / MA / top-feature plots, DE & normalized-count tables |
| `fastq_qc` | FASTQ(.gz) reads | Streaming Phred Q profile, Q20/Q30, per-cycle GC, read-length distribution, duplication & adapter-hit estimates, ambiguous-base rate, overrepresented sequence |
| `dna_vcf` | VCF variants | SNV/indel/MNP classes, Ti/Tv ratio, QUAL & PASS rates, allele-frequency spectrum, per-contig density, het/hom-alt ratio, variant classification table |
| `amplicon` | ASV/OTU/taxa × sample table | Observed features, Shannon, Simpson, Chao1; Bray-Curtis & Jaccard PCoA; top taxa relative abundance; differential taxa (Welch + BH) |
| `genomics_fasta` | FASTA(.gz) assemblies | Contiguity (N50/L50/N90), total length, GC%, N%, k-mer sets and pairwise k-mer Jaccard similarity (ANI proxy) across genomes |
| `generic_table` | Any CSV/TSV/Excel/JSON | Schema/cardinality/missingness, numeric distributions, PCA, Isolation Forest outlier screening |

See [docs/WORKFLOWS.md](docs/WORKFLOWS.md) for statistical methods and caveats, and [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) for the pipeline design.

---

## File Detection & Robustness

Real-world files rarely match textbook examples, so BioLens is deliberately conservative when guessing and tolerant when parsing:

- **Content beats file name.** Only files whose *contents* look like sequencing data (a real FASTQ header/`+`/sequence/quality pattern, `##fileformat=VCF`, GFF/BED/SAM columns, `>` FASTA headers) are labelled `fastq` / `fasta` / `vcf` / `gff` / `bed` / `sam`. A `.fastq` file full of garbage is reported as `unknown` instead of being forced through the FASTQ pipeline.
- **Tabular data is not assumed to be omics.** A delimited table becomes `numeric_matrix` (eligible for RNA-seq / amplicon analysis) only when its header carries omics vocabulary (`gene`, `transcript`, `OTU`, `ASV`, `taxon`, …) or its first column looks like feature IDs (`ENSG…`, `ASV_001`, `OTU_1`, `k__Bacteria`). Clinical, survey or business tables (`patient`, `age`, `BMI`, `diagnosis`, `revenue`, …) are labelled `table` and routed to `generic_table`; numeric data without omics evidence is also treated as a generic table.
- **The local model cannot override detected data kinds.** Workflow plans (LLM or heuristic) are filtered so a `table` can never trigger `rnaseq_de` or `amplicon`, and `fastq_qc` / `dna_vcf` / `genomics_fasta` only run when matching files exist.
- **Tolerant FASTQ parsing.** CRLF line endings, blank lines, wrapped sequence/quality lines, repeated headers after `+`, stray lines and files sliced mid-record (garbage before the first `@` header) are handled; only the affected records are skipped and counted. A strict mode (`iter_fastq(..., strict=True)`) is used by tests but not by the UI.
- **Tolerant table parsing.** Delimiters are guessed (`\t` > `;` > `|` > `,`), gzip/bzip2/xz are detected by magic bytes regardless of the file name, and malformed rows are skipped instead of aborting the run. Excel (`.xlsx`) and JSON/JSONL inputs are supported (`openpyxl`).
- **Archives.** `.zip`, `.tar.gz` and `.tgz` uploads are unpacked into a dedicated folder; path traversal, absolute paths, symlinks and nested archives are skipped, and size/member limits apply. Unreadable archives are kept with an explanatory note in the report instead of failing the upload.
- **Snakemake on Windows.** Runs execute with `--nolock` (each run owns its directory). If Snakemake still exits non-zero during shut-down (e.g. lock-folder cleanup) while every rule already produced its outputs, the verified results are kept with a note in `engine.json` instead of re-running the pipeline.

---

## How the Local 4B Model Is Used Safely

A 4B model can hallucinate, so BioLens treats it as **decision support**, not as the source of numerical truth:

1. **Facts first**: Every statistic, plot, q-value and QC flag is computed deterministically in Python/R before the LLM sees anything.
2. **Self-consistency**: Planner and interpreter run 1, 3 or 5 independent passes (default 3) at slightly different temperatures, majority-vote categorical fields, then run a synthesis pass. The inspected multi-pass plan is reused by the pipeline instead of paying for the identical vote twice.
3. **Grounding**: The prompt receives a compact JSON of computed metrics only and is forbidden from inventing numbers or identifiers.
4. **Verdict guardrail**: `quality_verdict` is forced to agree with deterministic QC flags (`FAIL` > `REVIEW` > `PASS`).
5. **Graceful degradation**: If Ollama is off, deterministic heuristics produce an honest report clearly labeled as heuristic mode.

---

## Project Structure

```
biolens/
├── start.bat                   # One-click Windows launcher (venv python + browser)
├── run.py                      # Web server launcher
├── requirements.txt            # Python dependencies
├── pyproject.toml              # Package metadata
├── app/
│   ├── main.py                 # FastAPI routes (upload, inspect, runs, downloads, Q&A)
│   ├── config.py               # Environment settings & tool discovery
│   ├── core/
│   │   ├── textio.py           # Compression-aware text I/O (gzip/bz2/xz by magic bytes)
│   │   ├── ingest.py           # Conservative file sniffing, checksums, manifest
│   │   ├── archives.py         # Safe ZIP / TAR.GZ expansion
│   │   ├── parsers.py          # Tolerant FASTA/FASTQ/VCF/table streaming parsers
│   │   ├── stats_utils.py      # Normalization, BH FDR, PCA/PCoA, diversity, N50
│   │   ├── plotting.py         # Matplotlib/Seaborn figure library
│   │   └── runner.py           # Run lifecycle + Snakemake orchestration
│   ├── workflows/              # 6 analysis modules + optional R bridge
│   ├── llm/                    # Ollama client, self-consistency, planner, interpreter, heuristics
│   ├── pipeline/
│   │   ├── Snakefile           # Snakemake DAG definition
│   │   └── cli_step.py         # CLI entrypoint for each rule
│   ├── report/                 # HTML & PDF report builders
│   ├── templates/              # Web UI + HTML report template
│   └── static/                 # CSS & JS (no CDN dependencies)
├── examples/generate_demo.py   # Synthetic datasets for all workflows
├── docs/                       # Architecture, workflows, API, troubleshooting
└── tests/                      # pytest suite
```

---

## API Overview

| Method | Endpoint | Description |
|---|---|---|
| `GET` | `/api/health` | Tool inventory, Ollama models, workflow catalog |
| `POST` | `/api/inspect` | Upload files, sniff formats, get LLM/heuristic workflow recommendation (`consult_llm`, `llm_passes`, `llm_model`) |
| `POST` | `/api/runs` | Launch a run from an inspected batch (`batch_id`, `workflow`, `params`, `inspect_plan`, `llm_options`) |
| `POST` | `/api/demo?kind=multi\|rnaseq\|amplicon` | Generate demo data and launch a full demo run |
| `GET` | `/api/runs` / `/api/runs/{id}` | Run history / full result overview |
| `GET` | `/api/runs/{id}/status` | Live stage and progress polling |
| `GET` | `/api/runs/{id}/download/pdf` | Download PDF report |
| `GET` | `/api/runs/{id}/download/html` | Download standalone HTML report |
| `GET` | `/api/runs/{id}/download/zip` | Download report + figures + tables + inputs |
| `POST` | `/api/runs/{id}/ask` | Ask the local model a grounded question about the results |

Full details in [docs/API.md](docs/API.md).

---

## Testing

```bash
pytest -q
```

Tests generate synthetic FASTQ, FASTA, VCF, count and ASV matrices, execute every workflow, verify figures and tables, and build both HTML and PDF reports. `tests/test_robustness.py` covers the defensive behaviour: clinical/sales tables never become omics matrices, LLM plans cannot force RNA-seq on non-omics data, truncated/wrapped/CRLF/garbage FASTQ files, gzip files with a wrong or missing extension, ZIP/TAR expansion and archive-safety limits, oversized-upload cleanup, and Snakemake shutdown handling. On Windows machines with restricted temp-directory permissions run `pytest -q --basetemp=.venv/_tmp/pytest_bt -p no:cacheprovider`.

---

## Limitations & Disclaimer

- BioLens is a **research decision-support tool**, not a clinical diagnostic device.
- RNA-seq DE uses a practical per-gene dispersion NB-GLM/Welch approach; for publication-grade analyses, follow the report's next steps and confirm with **DESeq2 / edgeR / limma** using your exact experimental design.
- FASTQ QC streams at most `BIOLENS_MAX_FASTQ_READS` reads per file by default; increase it for full-depth QC.
- VCF analysis is reference-free summary QC; functional annotation requires VEP/snpEff.
- Amplicon differential abundance uses Welch + BH on log-CPM; compositional methods (ANCOM-BC, ALDEx2) are recommended as follow-up.
- Always verify group labels, replicates, batch structure and biological interpretation manually.

---

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). Licensed under [MIT](LICENSE).
