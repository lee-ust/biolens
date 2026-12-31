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
- If Snakemake cannot execute (for example, restricted sandbox temp-directory permissions), BioLens automatically falls back to direct execution of the identical `plan → analyze → interpret → report` steps. `engine.json` and `snakemake.log` record what happened.

### R cross-check not present
- Install R 4.x and `install.packages("jsonlite")`. The R bridge is optional; Python statistics are authoritative.

### "No suitable numeric count matrix found"
- Ensure the first column contains feature identifiers and at least two other columns are numeric sample columns (CSV/TSV with header).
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
