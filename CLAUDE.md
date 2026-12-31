# itrails

A gwf analysis module made from the munch-group-tool Copier template
(`.copier-answers.yml` records the version). It runs standalone (`gwf run` in
this folder, configured by `analyses.yml`) and as a git submodule of a parent
gwf project that lists it in its own `analyses.yml`.

## Files

- `itrails_workflow.py`: `SCHEMA` (the module's configuration) and
  `build(gwf, config, *, prefix, output_dir, run_prefix)`, which adds the
  targets and returns them as `{step: [targets]}`. Also `itrails_workflow()`,
  the keyword interface of earlier versions, kept for existing parents.
- `scripts/`: the programs targets run, in the pixi `tool` environment.
  `split_maf.py` and `vcf_to_maf.py` are also imported when the workflow is
  defined (window boundaries), in the parent project's Python, so their
  module level must import only the standard library.
- `notebooks/`: the standard notebooks, run for every analysis in name order
  (`nb01_*.ipynb`, `nb02_*.ipynb`, ...; others are not run). `build()` says
  what each reads (`m.notebooks`). `nb01_summary` is in every module and
  gives `samples`, `populations`, `sexes`, `chromosomes`, `regions` and
  `parameters` the same names everywhere; keep it in step with SCHEMA.
  Kasper writes the rest and decides which other notebooks there are. They have
  their own environment, `notebooks/pixi.toml` and `pixi.lock`.
  The other notebooks there are older examples and are not run.
- `workflow.py`, `_gwfmodule.py`, `tools/`, `.gwfconf.json`,
  `.github/workflows/test.yml` and `template-update.yml`: owned by the
  template. Do not edit them here; changes belong in munch-group-tool and
  arrive with `copier update`.
- `test/test_module.py`: unit tests; `test/smoke/`: the small alignment,
  iTRAILS config and analyses.yml of the smoke run.
- `module.yml`: what the module does (summary, tasks, inputs, outputs, main
  settings, status), read to build the module catalogue. Keep it current
  when SCHEMA or the outputs change.
- Docs: a Quarto book at the root (`_quarto.yml`, `index.qmd`, `docs/`). Keep
  `docs/configuration.qmd` and `docs/outputs.qmd` in step with `SCHEMA` and
  the targets. `pixi run docs` draws the front page's graph from the example
  (tools/gwf2dot.py).

## Rules (they keep results reproducible)

- `itrails_workflow.py` imports only the standard library, PyYAML and gwf: it
  runs in the parent project's Python. Analysis software goes in
  `[feature.tool.dependencies]` / `[feature.tool.pypi-dependencies]` in
  pixi.toml and runs via `m.run` in specs.
- No work at import time, no global state, no mutable default arguments.
- Targets: `m.target_name(step, analysis[, window])`, outputs only under
  `m.path(...)`, `working_dir=m.workdir` on every AnonymousTarget, and every
  spec starts with `m.stamp(<scripts it runs>)`. Write to a temporary file and
  `mv` it into place last. (Exception: itrails-optimize updates
  best_model.yaml in place during the fit.) Do not stamp files an upstream
  target may produce, such as the iTRAILS config: declare them as inputs.
- No absolute paths in specs (gwf hashes spec text; moving the project must
  not rerun anything). Use `m.script()`, `m.file()`, `m.path()`.
- `build()` reads no input files, except those that decide which targets
  there are (a sample table): these with `m.table(path, read=...,
  analysis=name)`, and skip the analysis when it returns None (the workflow
  has yet to make the file). See docs/developing.qmd.
- Every configuration key is in `SCHEMA` with a description.
- After changing pixi.toml: `pixi install --all`, commit pixi.lock.

## Checks

    pixi run test            # unit tests
    pixi run smoke           # every step on test/smoke/, local backend (~15 min on one CPU)
    pixi run release-check   # both, in a fresh clone; before tagging

CI runs the unit tests and the smoke run. Releases are tags (vX.Y.Z). Kasper runs `pixi run release
<major|minor|patch>`: tools/release.sh runs release-check and commits the
new version in pixi.toml ("Release vX.Y.Z"; never edit that line by hand).
When main is pushed, the Tests workflow's release job
(tools/publish-release.sh) tags and releases it once the tests pass.

Defining the workflow fails on uncommitted changes unless `GWF_ALLOW_DIRTY=1`
is set (the pixi tasks set it). gwf also refuses to define a workflow whose
input files are missing, which is why `example_fit` (downloaded data) is
commented out in analyses.yml.

## GWF

For a compact local reference to the GWF API, CLI, and common patterns, see
[`claude-gwf-ref.md`](./claude-gwf-ref.md). In gwf 2.1, the local backend
ignores executors (hence `m.run`), `AnonymousTarget`'s default `working_dir`
is "." (the folder gwf was started from), spec hashes are off unless
`use_spec_hashes` is set (`.gwfconf.json` sets it), and the local backend's
settings are `backend.local.port` / `backend.local.host`.

## iTRAILS

The pipeline runs [iTRAILS](https://itrails.readthedocs.io/en/docs-stable/)
(TRAILS coalescent HMM). For a local reference to its CLI, config format,
model parameters, and exact output file names, see
[`claude-itrails-ref.md`](./claude-itrails-ref.md). Consult it before
touching the templates in `itrails_workflow.py`. iTRAILS runs in the isolated
pixi environment `tool`; specs invoke it as
`pixi run --frozen --manifest-path pixi.toml -e tool itrails-...`.
Each likelihood evaluation takes minutes even on small data: `t_upper` (or
`t_3` with `N_ABC`) must be optimized, and fewer intervals (`n_int_AB`,
`n_int_ABC`) make it much faster.
