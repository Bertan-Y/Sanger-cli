# Contributing to sanger-cli

Thank you for your interest in contributing to **sanger-cli**! Whether you are fixing a bug, adding a new BLAST provider, improving chromatogram re-calling, or refining translations, we appreciate your help.

---

## Development Setup

1. **Fork** the repository and clone your fork:
   ```bash
   git clone https://github.com/<your-username>/sanger-cli.git
   cd sanger-cli
   ```
2. **Create a virtual environment** and install in editable mode:
   ```bash
   python3 -m venv .venv
   source .venv/bin/activate
   pip install --upgrade pip
   pip install -e .
   pip install pytest
   ```
3. **Create a feature/fix branch**:
   ```bash
   git checkout -b feat/your-feature-name
   ```

---

## Running Tests

Run the full test suite before and after making changes:

```bash
python3 -m pytest -q
```

All tests must pass without requiring live network access (remote BLAST calls should be mocked in unit tests).

---

## Adding a New BLAST Provider

1. Define a new `ProviderSpec` entry in `sanger_cli/blast_providers.py` (`PROVIDERS`).
2. Implement the query adapter returning `list[BlastHit]` and wire it into `query_provider(...)`.
3. Add localized provider name and description keys (`blast.prov.<id>.name` and `blast.prov.<id>.desc`) to both `TR` and `EN` dictionaries in `sanger_cli/i18n.py`.
4. Add unit tests under `tests/` mocking network/local responses.

---

## Adding or Updating i18n Keys

`sanger-cli` maintains full bilingual parity between Turkish (`TR`) and English (`EN`) in `sanger_cli/i18n.py`:

- Whenever you add a key to `TR`, add the corresponding key to `EN` (and vice versa).
- Keep placeholder names (e.g., `{count}`, `{path}`, `{provider}`) identical across both languages.
- Verify that `test_i18n` tests pass.

---

## Pull Request Checklist

- [ ] Code follows existing module structure and type-annotation style.
- [ ] Both `TR` and `EN` translation keys are updated if user-facing text changed.
- [ ] New functionality or bug fixes include unit tests in `tests/`.
- [ ] `python3 -m pytest -q` passes locally with zero failures.
- [ ] Documentation (`README.md` and `README.tr.md`) is updated if CLI options or features changed.
