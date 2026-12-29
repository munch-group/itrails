
# iTRAILS workflow component

A [GWF](https://gwf.app/) workflow around [iTRAILS](https://itrails.readthedocs.io/en/docs-stable/), which fits the TRAILS coalescent hidden Markov model ([Rivas-González et al., 2024](https://doi.org/10.1371/journal.pgen.1010836)) to a four-genome MAF alignment (species A, B, C and an outgroup) and decodes gene-tree topologies along the genome.

For each analysis the workflow chains three targets, each writing to its own subfolder of the analysis folder:

1. `itrails-optimize` — maximum-likelihood fit of ancestral population sizes and split times → `optimize/{name}.best_model.yaml`
2. `itrails-viterbi` — most likely hidden-state sequence along the alignment → `viterbi/{name}.viterbi.csv`
3. `itrails-posterior` — per-position posterior state probabilities → `posterior/{name}.posterior.csv`

The repository works both **standalone** and as a **git submodule** component of a larger gwf project. iTRAILS itself runs in an isolated pixi environment defined in `pixi.toml` (it pins numpy/scipy/numba), so nothing needs to be installed beyond pixi.

📖 **Documentation:** [munch-group.github.io/itrails](https://munch-group.github.io/itrails/) — rendered from the `docs/` pages with Quarto and published on every push to `main`. Build it locally with `pixi run quarto render`.

## Standalone use

The repo ships a 10 Mb simulated great-ape-like alignment (`data/simulated_alignment.maf`, made with msprime by `scripts/simulate_data.py`), and `analyses.yml` points at it out of the box. To use the real great-ape alignment instead (183 MB, hg38/panTro5/gorGor5/ponAbe2), download it with `pixi run download-example` and enable the `example_fit` analysis in `analyses.yml`.

Edit `analyses.yml` (analyses, Slurm account) and the per-analysis optimization config (see `config/example.yaml`), commit, then:

```bash
pixi install --all        # once: the environments pinned by pixi.lock
pixi run gwf run          # on a Slurm cluster: gwf config set backend slurm
pixi run gwf status
```

Any `gwf` command refuses to define the workflow while the repository has uncommitted changes, so that every result can be traced to a commit; set `GWF_ALLOW_DIRTY=1` while trying things out. To test locally, start a worker pool in a second terminal with `pixi run gwf -b local workers` and use `gwf -b local run`.

Outputs land in `steps/itrails/{name}/`, one subfolder per step (`alignment/`, `split/`, `optimize/`, `viterbi/`, `posterior/`, `concat/`). `steps/itrails/config.yml` and `provenance.json` record the configuration used, the commit and the hash of `pixi.lock`. Once results exist, `pixi run docs` executes `notebooks/example.ipynb`, which gives a first look at them.

Checks:

```bash
pixi run test             # unit tests: configuration and targets (nothing runs)
pixi run smoke            # every step on a 40 kb alignment, local backend (minutes)
pixi run release-check    # the checks before a release: both, in a fresh clone of the commit
```

CI runs both on every push and pull request. Parent projects pin the
submodule to release tags (see Develop below for releasing).

## Use as a submodule

This repository is a gwf analysis module made from the [munch-group-tool](https://github.com/munch-group/munch-group-tool) template. Add it to the parent project:

```bash
git submodule add https://github.com/munch-group/itrails.git modules/itrails
```

The parent uses the same `workflow.py`, `_gwfmodule.py` and `.gwfconf.json` as this repository, and lists the module in its `analyses.yml` with the same keys as here:

```yaml
account: my-project

modules:
  itrails:                      # prefixes the target names
    path: modules/itrails
    output_dir: steps/itrails
    resources:
      optimize: {cores: 64, memory: 128g, walltime: "48:00:00"}
    analyses:
      - name: primates
        maf: data/alignment.maf
        config: config/itrails_config.yaml
```

Paths are relative to the parent project. Each target runs its command inside the submodule's pixi `tool` environment (`pixi run --frozen -e tool ...` with the submodule's manifest), which works on both the local and slurm backends; install it with `python _gwfmodule.py install-envs` before submitting jobs. Another module can use the results by reference, e.g. `"@itrails:concat_viterbi/primates:csv"`.

Parent projects written for earlier versions can still call `itrails_workflow(gwf=gwf, analyses=[...], output_dir=..., optimize_options=...)` from their own `workflow.py`; target names and output paths are unchanged. See [docs/submodule.qmd](docs/submodule.qmd).

## Windowed analyses

```bash
pixi run test
pixi run smoke
pixi run lint            # and `pixi run format`
pixi run docs            # render the documentation site into docs/_build
pixi run commit          # commit staged changes with a message written by Claude
pixi run release-check   # the checks before a release
pixi run release minor   # checks, then commits the new version; push main and CI releases it
```

To release a version, run `pixi run release minor` (or `major`, `patch`, an
exact version) on `main` with everything committed. It runs the release
check and commits the new version in `pixi.toml` as "Release vX.Y.Z". Push
`main` (`git push`, or `walls push main` outside the box if walls boxes are
used in this folder) and that is all: once the tests
pass, the Tests workflow creates the tag and the GitHub release. The script
also prints how to move a parent project to the new version.

A `vcf2maf` step (`itrails_vcf2maf_{name}`, running `scripts/vcf_to_maf.py`) reconstructs the **first haplotype** of each sample (`haplotype: 2` selects the second) by writing its phased variant alleles onto the reference sequence, and writes `alignment/{name}.maf` in 1 Mb blocks (`block_size`). Everything downstream — optimize, windowing, decode, concat — is unchanged.

**The `fasta` key is optional.** Without it, sequences are reconstructed from the VCF records alone — meant for all-sites *genome* VCFs, where every callable position has a record carrying its REF base. Any position without a record for a sample is written as `N`, and the `REF` pseudo-sample is assembled from the REF fields of the records. Contig names, lengths and order then come from the `##contig` header lines (lengths required). One caveat: banded gVCF non-variant blocks (`END=` records) only carry the base at their anchor position, so with such files the block interiors come out as `N` — the converter warns about this, and supplying `fasta` fills them from the reference.

Notes:

- **Samples double as species names**: use the sample IDs in the config's `species_list` (IDs must not contain `.`). The reserved name `REF` stands for the reference sequence itself — handy when the reference genome *is* the outgroup, as with macaque for baboons.
- Samples may be spread over multiple VCFs (per-sample or per-region files); each file contributes the samples in its header. Files must be coordinate-sorted in the same contig order as the FASTA (or the first file's header).
- **gVCF semantics by default**: positions not covered by any record (and any non-SNP or missing call, which reference coordinates cannot represent) become `N`. For plain VCFs where "no record" means reference-equal, set `mask_uncovered: false` (needs `fasta`). `FILTER` is ignored — pre-filter if needed.
- `regions: [chr1, chr2]` restricts the analysis to selected contigs (default: every contig in the FASTA or VCF headers).
- Windowed VCF analyses compute window boundaries from contig lengths, so the alignment does not have to exist when the workflow is defined: with `fasta` from the index `{fasta}.fai` (`samtools faidx`), without it from the VCF `##contig` lines (the VCFs must then exist when the workflow is defined).

## Reference notes

- `claude-itrails-ref.md` — iTRAILS CLI, config format, model parameters, and output files
- `claude-gwf-ref.md` / `gwf.md` — GWF API, CLI, and patterns

## Reproducibility and template updates

`pixi.lock` is committed and jobs run with `pixi run --frozen`; every job script starts with the hashes of `pixi.lock` and of the scripts it runs, and gwf's spec hashes are on (`.gwfconf.json`), so a changed script or environment reruns exactly the affected targets, while moving or cloning the project reruns nothing. See [docs/reproducibility.qmd](docs/reproducibility.qmd).

`workflow.py`, `_gwfmodule.py`, `tools/` and the CI workflows come from the munch-group-tool template (`.copier-answers.yml` records the version). Change them there; a weekly workflow opens a pull request here when the template has a new release, or update by hand with `pixi exec copier update`.
