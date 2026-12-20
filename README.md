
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

CI runs both on every push and pull request. To release a version, on `main`
with everything committed, run `pixi run release minor --dry-run`, then
`pixi run release minor` (or major, patch). `tools/release.sh` needs no
network: it takes the next version from the latest local tag, runs
`release-check`, tags the commit locally and prints one `gh` command; run
that anywhere you are logged in to GitHub, after pushing `main`, to check
that the Tests workflow passed and create the GitHub release and tag.
Parent projects pin the submodule to these tags.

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

For a genome-scale alignment, set `window_size` (per analysis, or for all analyses of the module), e.g.:

```yaml
analyses:
  - name: primates
    maf: data/alignment.maf
    config: config/itrails_config.yaml
    window_size: 2000000
    species: [hg38, panTro5, gorGor5, ponAbe2]
```

The alignment is then split into 2 Mb windows at MAF-block boundaries (lossless — iTRAILS treats each block as an independent sequence), every window is decoded as its own job, and the per-window CSVs are concatenated into `concat/{name}.viterbi.csv` / `concat/{name}.posterior.csv`, each row prefixed with `window`, `chrom`, `block_start` and `src_block` columns that place it on the genome. The window MAFs and the `windows.tsv` / `blocks.tsv` manifests live in `split/`, and the per-window decode files in `viterbi/` and `posterior/`.

- **`fit: genome`** (default) fits the model once on the whole alignment and decodes every window with it — the standard coalescent-HMM setup.
- **`fit: window`** fits a separate model per window (one heavy `itrails-optimize` job each) for studying parameter variation along the genome; expect noisy estimates from small windows.

Notes:

- Windows are binned by the start coordinate of the `reference` species' line in each block (first line of the block if `reference` is unset). Blocks are never split, so window edges are approximate at block granularity.
- Set `species` to the iTRAILS `species_list` so the splitter drops the same incomplete blocks the iTRAILS parser would skip; otherwise the block-index annotation in the concatenated CSVs assumes every block parses.
- Window boundaries are derived from the MAF **when the workflow is defined** (the scan is cached by file size/mtime), so the MAF must already exist — if an upstream target produces it, run that part first.
- `resources` for `viterbi`/`posterior` (and `optimize` with `fit: window`) apply to *each* per-window job, so size them for a single window. The concatenated posterior CSV has one row per alignment position and can get very large for a whole genome.

## Starting from phased VCFs instead of an alignment

For closely related species that were all mapped and variant-called against the same reference genome — e.g. baboon species against the macaque genome — the shared coordinate system makes the genomes implicitly aligned, and the workflow can build the four-species alignment itself from phased (g)VCFs. Give `vcf`, `fasta` and `samples` instead of `maf`:

```yaml
analyses:
  - name: baboons
    vcf: [data/papio.g.vcf.gz, data/theropithecus.g.vcf.gz]  # or a single path
    fasta: data/rheMac10.fa           # reference the VCFs were called against
    samples: [pAnubis1, pHamadryas1, pCynocephalus1, REF]    # A, B, C, outgroup
    config: config/baboons_config.yaml
    window_size: 2000000
```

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
