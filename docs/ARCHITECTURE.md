# Architecture

## Data flow

```
Browser (single-page UI)
   │  POST /api/inspect (multipart upload)
   ▼
FastAPI ──► data/uploads/<batch_id>/inputs/*
   │         sniff_file() → format, delimiter, records, header, SHA-256
   │         recommend_workflows() → Qwen 4B self-consistency + heuristics
   ▼  POST /api/runs
RunManager.create_run()
   │  stage into data/runs/<run_id>/inputs/
   │  write pipeline_config.json (Snakemake DAG config), user_params.json, status.json
   ▼
Snakemake (app/pipeline/Snakefile, workdir = run_dir)
   ├─ plan        → plan.json (LLM/heuristic workflow decision)
   ├─ analyze     → results/<workflow>.json + figures/*.png + tables/*.csv  [one rule per workflow]
   │                 └─ optional R cross-check (r_bridge.py)
   ├─ interpret   → interpretation.json (3-pass self-consistency + synthesis, QC guardrails)
   ├─ report      → report.html + report.pdf + report_data.json
   └─ finalize    → done.flag
   ▼
FastAPI serves status, overview, figures, CSVs, PDF/HTML/ZIP, and grounded Q&A
```

## Uniform result contract

Every workflow module returns the same JSON schema written to `results/<workflow>.json`:

```json
{
  "workflow": "rnaseq_de",
  "title": "RNA-seq Differential Expression",
  "summary": {"Samples": 6, "Features tested": 600, "Significant (FDR<0.05)": 52},
  "metrics": {"comparison": "treated vs control", "pca": {...}},
  "tables": [{"title": "...", "path": "tables/...", "columns": [...], "rows": [...], "n_total": 600}],
  "figures": [{"title": "...", "path": "figures/volcano.png", "caption": "..."}],
  "quality_flags": [{"severity": "pass|warn|fail|info", "check": "...", "message": "..."}],
  "warnings": [],
  "insights_input": {...}
}
```

This contract is what keeps the UI, HTML report, PDF report and LLM interpretation consistent.

## Why self-consistency?

A 4B-parameter model can be inconsistent on structured decisions. For both workflow planning and result interpretation, BioLens:
- runs `BIOLENS_LLM_PASSES` (default 3) independent requests with escalating temperature,
- parses and validates required JSON keys (with retry on malformed output),
- majority-votes categorical fields (`primary_workflow`, `quality_verdict`) and merges lists/dicts,
- runs one final low-temperature synthesis pass to produce coherent prose.

Deterministic data (statistics, QC flags) is never delegated to the model, and the final `quality_verdict` is overridden if it contradicts computed flags.

## Engine fallback

Snakemake is the primary orchestrator (invoked with `--nolock`; each run owns its directory). If the Snakemake executable cannot run in a given environment, `RunManager` transparently invokes `app.pipeline.cli_step run`, which executes the exact same `plan → analyze → interpret → report` steps. One special case: when Snakemake exits non-zero *after* every rule completed (e.g. `PermissionError` while deleting `.snakemake/locks` on Windows), `RunManager` verifies the deliverables (`done.flag`, `report.pdf`, `report.html`, `results/*.json`, empty `.snakemake/incomplete`) and keeps the outputs, recording the exit detail as a note in `engine.json` instead of repeating the analysis. The engine used is shown in the UI and report.

## Privacy & safety

- Uploads are sanitized against path traversal (`_safe_rel`), bounded by `MAX_UPLOAD_BYTES` and `MAX_FILES_PER_RUN`, and staged inside the run directory. `.zip` / `.tar.gz` / `.tgz` archives are expanded by `app/core/archives.py`, which rejects absolute paths, `..` traversal and symlinks, skips nested archives, ignores `__MACOSX`/dot-files, and enforces `MAX_ARCHIVE_BYTES` / `MAX_ARCHIVE_MEMBERS`.
- Format detection is conservative: only structural content evidence labels a file `fastq` / `fasta` / `vcf` / `gff` / `bed` / `sam`; only omics vocabulary, feature IDs or sample-like count columns label a table `numeric_matrix`. Workflow plans are filtered against the manifest (`filter_workflows`) so the LLM cannot schedule a workflow the data cannot support.
- The only outbound request is to the local Ollama HTTP endpoint (`OLLAMA_HOST`, default loopback).
- No telemetry, analytics or external CDN assets are used.
