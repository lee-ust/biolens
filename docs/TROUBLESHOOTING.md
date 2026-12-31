# Troubleshooting

### `ModuleNotFoundError: No module named 'uvicorn'` (or `fastapi`, `numpy`, ...)
- You launched with a bare `python run.py`, which uses the system Python on PATH instead of the project virtualenv. Dependencies live in `.venv` only.
- **Fix:** on Windows double-click `start.bat` (or run `.venv\Scripts\python.exe run.py`). On Linux/macOS use `source .venv/bin/activate && python run.py`.
- `start.bat` pins the venv interpreter, sets project-local `TMP`/`TEMP`/`TMPDIR`/`MPLCONFIGDIR`, and opens the browser once the server is healthy. If `.venv` is missing it creates it and installs `requirements.txt`.

### Ollama shows "offline"
- Start Ollama (`ollama serve`) and pull a Qwen model: `ollama pull qwen3.5:4b`.
- If Ollama listens on another host/port, set `OLLAMA_HOST=http://host:11434`.
- With a different installed model, set `BIOLENS_OLLAMA_MODEL=<model-name>`.
- BioLens still works without Ollama: deterministic heuristics generate the workflow plan and interpretation, clearly labeled in the report.

### Snakemake missing or fails
- Install with `pip install "snakemake>=8"`.
- On Windows, ensure the project's `.venv\Scripts` is on PATH or use `start.bat` (BioLens locates `.venv/Scripts/snakemake.exe`, `.venv-sm2/Scripts/snakemake.exe` or PATH automatically).
- On **Python 3.14 + Windows**, `immutables` (a Snakemake dependency) has no prebuilt wheel and requires MSVC Build Tools. Workaround: install Snakemake into a separate Python 3.12 helper environment, e.g. `uv venv --python 3.12 .venv-sm2 && uv pip install --python .venv-sm2/Scripts/python.exe snakemake`; BioLens will detect that executable while your analysis steps still run in the main Python environment.
- BioLens always passes `--nolock` because every run owns its working directory; this avoids the Windows `PermissionError: [WinError 5] ... .snakemake\locks` crash Snakemake 9 can hit while releasing its lock after the DAG has already finished. If Snakemake still exits non-zero after all rules completed (verified via `done.flag`, `report.pdf`, `results/*.json` and an empty `.snakemake/incomplete`), BioLens keeps the verified outputs and records the exit detail in `engine.json` instead of re-running the analysis.
- If Snakemake cannot execute at all (for example, restricted sandbox temp-directory permissions), BioLens automatically falls back to direct execution of the identical `plan → analyze → interpret → report` steps. `engine.json`, `snakemake.log` and `direct_run.log` record what happened.

### A table was analysed as sequencing / "omics" data even though it is not
- BioLens classifies delimited tables as `numeric_matrix` only with positive omics evidence: omics header vocabulary (`gene`, `transcript`, `OTU`, `ASV`, `taxon`, …), feature-ID-like first column (`ENSG…`, `ASV_001`, `OTU_1`, `k__Bacteria`), or sample-like columns with count/abundance values. Clinical, survey, finance or other ordinary tables are labelled `table` and only offered `generic_table`.
- Check the detected kinds shown in the plan step (API: `manifest.files[].kind` and `manifest.files[].metadata.omics_evidence`).
- If a genuine count matrix lacks omics-looking names, either rename the feature column to `gene`/`feature`/`OTU` or pick `rnaseq_de` / `amplicon` manually in the UI workflow selector. Conversely, a non-omics numeric table that you still want RNA-seq on can be forced the same way, but the workflow will only accept a feature × sample matrix with ≥2 numeric sample columns.

### My FASTQ produced an error or was reported as "unknown"
- BioLens parses FASTQ tolerantly: CRLF, blank lines, wrapped lines, repeated headers, stray lines and a truncated final record no longer abort the run. Empty or unreadable FASTQ files show up as an empty QC row with a `parse_note`; check the "FASTQ parsing" and "FASTQ resilience" flags for tolerated issue counts.
- A file is only labelled `fastq` if a real FASTQ record is found near the start (within the first ~20 non-empty lines, so files sliced mid-record still work). A `.fastq`-named file containing arbitrary text, HTML or binary data is reported as `unknown` — verify it is really FASTQ (`head -4 file.fastq` should show `@name`, sequence, `+`, quality).
- Truncated uploads from older versions (512 MB limit) are complete FASTQ prefixes and can still be analysed; re-upload the full file if you need all reads.
- If sequences are longer than 5 Mb or thousands of wrapped lines appear without a `+` line, the file is rejected as "not FASTQ" rather than exhausting memory.

### Upload fails with "Upload too large" (HTTP 413)
- Default per-file limit is 4 GB (`BIOLENS_MAX_UPLOAD_BYTES=4294967296`). Compress large FASTQ/FASTA files (gzip, or a `.zip` archive — both are expanded automatically on upload) or upload a subset.
- To raise the limit, set `BIOLENS_MAX_UPLOAD_BYTES` (bytes) before starting `start.bat`, e.g. `set BIOLENS_MAX_UPLOAD_BYTES=8589934592` (8 GB).
- ZIP/TAR expansion is bounded by `BIOLENS_MAX_ARCHIVE_BYTES` (default 8 GB extracted) and `BIOLENS_MAX_ARCHIVE_MEMBERS` (default 5000 files).

### A ZIP / TAR.GZ archive was not expanded
- Supported: `.zip`, `.tar.gz`, `.tgz`. Expansion happens during inspection/upload; each expanded archive shows a note such as `Expanded 'reads.zip' into 12 file(s).` in the plan step.
- Corrupt, truncated or password-protected archives are kept as an `archive` entry with the note "Archive was not expanded (unsupported, truncated or empty)" and do not block other files. Extract it manually and upload the contents.
- For safety, path traversal (`../`), absolute paths, symlinks and nested archives inside an archive are skipped; `__MACOSX` and dot-files are ignored.

### R cross-check not present
- Install R 4.x and `install.packages("jsonlite")`. The R bridge is optional; Python statistics are authoritative.

### "No suitable numeric count matrix found"
- Ensure the first column contains feature identifiers and at least two other columns are numeric sample columns (CSV/TSV with header).
- Only files detected as `numeric_matrix` are considered (see the table-detection rule above). A clinical or generic numeric table is not a count matrix; run `generic_table` for it instead.
- Add a sample metadata file with a `group` or `condition` column if sample names do not share group prefixes (`ctrl_1`, `treat_1`, ...).

### Group labels look wrong
- The UI accepts an explicit `groups` JSON such as `{"ctrl_1":"control","ctrl_2":"control","treat_1":"treated"}` in the Plan step.
- Group labels are inferred from metadata columns (`group`, `condition`, `treatment`, `phenotype`, `class`, `disease`, `genotype`) or from the prefix before the first `_`/`-` in sample names. Always verify the `group_assignments` entry in the report.

### FASTQ run is slow
- BioLens streams up to `BIOLENS_MAX_FASTQ_READS` reads per file (default 100,000) to keep local runs predictable. Increase the variable for full-depth QC.

### PDF export fails
- PDF generation uses pure-Python ReportLab; if a figure is corrupted it is skipped rather than failing the run. Check `report.html` as a fallback and print to PDF from the browser.

### Windows temp-directory errors during install
- Some sandboxed Windows environments disable `%TEMP%`. Set `TMP`, `TEMP` and `TMPDIR` to a writable directory before `pip install`.

### Interpretation mentions uncertain biology
- A local 4B model is decision support only. Increase `BIOLENS_LLM_PASSES` (e.g. 5) for more voting passes, and verify pathway/biological claims against primary literature and dedicated Bioconductor tools.
