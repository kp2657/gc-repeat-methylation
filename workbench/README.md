# Running in the Workbench

1. Clone this repo into the Workbench JupyterLab workspace (outside `results/`).
2. `git config core.hooksPath .githooks` so the person-level data guard runs on every commit.
3. Install: `python -m pip install -e . pyyaml pandas pytest`
4. Run stages from the repo root. Each stage writes a manifest next to its aggregate output.
5. Commit only code, config, docs and masked aggregates. Push to a private remote.
