# Contributing to BioLens

Contributions are welcome — especially new workflows, statistical improvements, and LLM grounding checks.

## Development setup

```bash
python -m venv .venv
.venv\Scripts\activate      # or source .venv/bin/activate
pip install -r requirements.txt
pip install -e ".[dev]"
pytest -q
python run.py --reload
```

## Adding a workflow

1. Create `app/workflows/<name>.py` implementing a function `(files: list[dict], run_dir: Path, params: dict) -> dict` that returns the uniform result schema in `app/workflows/base.py` (use `WorkflowResult`).
2. Register the workflow in `app/pipeline/cli_step.py:DISPATCH` and `app/llm/heuristics.py:WORKFLOW_CATALOG` and `heuristic_recommend()`.
3. Add the wildcard value to `app/pipeline/Snakefile:wildcard_constraints`.
4. Add a deterministic interpretation branch in `app/llm/heuristics.py:heuristic_interpret()`.
5. Add a synthetic fixture to `examples/generate_demo.py` and a test in `tests/test_workflows.py`.

## Guidelines

- Never send user data to external services; Ollama must stay local by default.
- Keep all numerical claims deterministic and computed before invoking the LLM.
- Use `WorkflowResult` for consistent summaries, QC flags, figures and tables.
- Include QC flags (`pass`/`warn`/`fail`/`info`) for every workflow.
- Run `pytest -q` before opening a pull request.

## License

By contributing you agree that your work is licensed under the MIT License.
