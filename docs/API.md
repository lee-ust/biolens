# REST API

Base URL: `http://127.0.0.1:8765` (configurable via `BIOLENS_HOST` / `BIOLENS_PORT`).
Interactive OpenAPI docs are available at `/docs` when the server is running.

## `GET /api/health`
Returns version, discovered executables (`python`, `snakemake`, `Rscript`, `ollama`), Ollama status and available models, limits, and the workflow catalog.

## `POST /api/inspect`
Multipart form: `files` (one or more files), `consult_llm` (bool, default `true`), `llm_passes` (1–5, default `3` when omitted), `llm_model` (optional installed Ollama model name).
Stages files into `data/uploads/<batch_id>/`, expands `.zip` / `.tar.gz` / `.tgz` archives, sniffs formats conservatively (compression detected by magic bytes; tables only become `numeric_matrix` with omics evidence), and returns:
```json
{
  "batch_id": "batch_ab12cd34ef",
  "manifest": {"n_files": 2, "detected_kinds": ["numeric_matrix", "table"], "files": [...],
               "archive_notes": ["Expanded 'reads.zip' into 12 file(s)."]},
  "recommendation": {"primary_workflow": "rnaseq_de", "workflows": [...],
                     "rationale": "...", "confidence": 0.85, "source": "llm"}
}
```
`recommendation.workflows` is always filtered to workflows supported by the detected kinds (e.g. a `table` never yields `rnaseq_de`). Files larger than `BIOLENS_MAX_UPLOAD_BYTES` (default 4 GB) are rejected with HTTP 413 and a human-readable limit message; the partial batch directory is cleaned up.

## `POST /api/runs`
JSON body:
```json
{"batch_id": "batch_ab12cd34ef", "workflow": "auto", "params": {"min_count": 10, "lfc_threshold": 1.0},
 "inspect_plan": {...}, "llm_options": {"consult_llm": true, "llm_passes": 3, "llm_model": null}}
```
`workflow` may be `"auto"` or any workflow ID from `/api/workflows`. Passing `inspect_plan` (the `recommendation` object from `/api/inspect`) lets the pipeline reuse the multi-pass LLM plan instead of voting again; the requested workflows are re-filtered against the run manifest so unsupported workflows are dropped, falling back to the deterministic baseline if nothing remains. Returns `{"run_id": "...", "status_url": "..."}`; `400` if no usable input files were supplied. `GET /api/runs/{id}` reports `engine` (`snakemake`, `direct_python` or `direct_python_fallback`) and any shutdown note recorded in `engine.json`.

## `POST /api/demo`
Optional query parameter `kind` = `multi` (default), `rnaseq`, or `amplicon`. Generates synthetic data and launches a full demo run.

## `GET /api/runs`
Returns `{"runs": [{"run_id", "status", "progress", "primary_workflow", "n_files", "has_pdf"}, ...]}`.

## `GET /api/runs/{run_id}/status`
Returns live stage, message, progress and history array.

## `GET /api/runs/{run_id}`
Full overview: `status`, `manifest`, `plan`, `results` (array of uniform result objects), `interpretation`, `engine`, and `report_data`.

## `GET /api/runs/{run_id}/files/{rel_path:path}`
Serves any file inside the run directory (`figures/volcano.png`, `tables/differential_expression.csv`, `snakemake.log`, `engine.json`). HTML files are served inline for browser preview; other types are served as downloads. Path traversal is rejected.

## Downloads
- `GET /api/runs/{run_id}/download/pdf` → `BioLens_<run_id>_report.pdf`
- `GET /api/runs/{run_id}/download/html` → standalone HTML report (base64-embedded figures)
- `GET /api/runs/{run_id}/download/zip` → report + figures + tables + inputs + logs

## `POST /api/runs/{run_id}/ask`
JSON body `{"question": "..."}`. Returns a grounded answer from the local Qwen model using the run's computed metrics and insights as context.

## cURL example

```bash
curl -F "files=@examples/data/rna_seq_counts.csv" \
     -F "files=@examples/data/sample_metadata.csv" \
     http://127.0.0.1:8765/api/inspect
# copy batch_id from response, then:
curl -X POST http://127.0.0.1:8765/api/runs \
     -H "Content-Type: application/json" \
     -d '{"batch_id":"batch_...","workflow":"auto","params":{}}'
curl http://127.0.0.1:8765/api/runs/run_.../download/pdf -o report.pdf
```
