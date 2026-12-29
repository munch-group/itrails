"""
itrails: a gwf analysis module for iTRAILS.

Fits the TRAILS coalescent HMM (Rivas-Gonzalez et al., 2024) to a four-genome
MAF alignment and decodes gene-tree topologies along the genome. This file is
the module's entry point: `SCHEMA` is the configuration it accepts and
`build()` adds its targets to a gwf Workflow. The standalone `workflow.py`
and parent projects both call `build()` through
`_gwfmodule.workflow_from_yaml`, with the module's section of an
analyses.yml as `config`.

Every step writes to its own subfolder of `{output_dir}/{name}/`. Per
analysis, three targets are chained:

    optimize   (MAF + config.yaml -> optimize/{name}.best_model.yaml)
    viterbi    (best_model + MAF  -> viterbi/{name}.viterbi.csv)
    posterior  (best_model + MAF  -> posterior/{name}.posterior.csv)

With a `window_size`, the alignment is instead split into fixed-size genomic
windows at MAF-block boundaries (lossless: iTRAILS treats blocks as
independent sequences) written to `split/`, each window is decoded separately
(`viterbi/w0000.viterbi.csv`, ...), and the per-window CSVs are concatenated
into genome-wide `concat/{name}.viterbi.csv` / `concat/{name}.posterior.csv`
annotated with window and block coordinates. The model is fitted once on the
whole alignment (`fit: genome`, the default) or independently per window
(`fit: window`, e.g. to study parameter variation along the genome).

Instead of a ready-made MAF, an analysis can start from phased (g)VCFs with
`vcf` + `samples` (4 sample IDs, first haplotype each; the reserved name REF
is the reference sequence itself), optionally plus `fasta`. This suits
closely related species all mapped to the same outgroup reference, e.g.
baboon samples against the macaque genome, where shared coordinates make the
genomes implicitly aligned. A `vcf2maf` step writes `alignment/{name}.maf`
and everything downstream is identical.

`itrails_workflow()` keeps the keyword interface of earlier versions for
parent projects that call it directly; it translates its arguments into a
configuration for `build()`.

Rules for this file (see the munch-group-tool template's README for why):
import only the standard library, PyYAML and gwf; do no work at import time;
name targets with `m.target_name()` and write outputs under `m.path()`; give
every AnonymousTarget `working_dir=m.workdir`; start every spec with
`m.stamp(...)` of the scripts and configuration files it reads.

See claude-itrails-ref.md for the iTRAILS CLI and file formats.
"""

import hashlib
import importlib.util
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

from gwf import AnonymousTarget

COMPONENT_DIR = Path(__file__).parent.resolve()


def _load(path, stem):
    """Import `path` under a name unique to this module's folder."""
    name = f"_{stem}_" + hashlib.sha256(str(path).encode()).hexdigest()[:12]
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        try:
            spec.loader.exec_module(module)
        except BaseException:
            del sys.modules[name]
            raise
    return sys.modules[name]


def _helpers():
    """This module's own copy of _gwfmodule.py, under a name unique to it."""
    return _load(COMPONENT_DIR / "_gwfmodule.py", "gwfmodule")


def _script_module(name):
    """
    A module from scripts/, imported without touching sys.path. Sharing the
    code between the targets (run time) and the workflow definition
    guarantees both derive the same windows and contigs from the same inputs.
    """
    return _load(COMPONENT_DIR / "scripts" / f"{name}.py", f"itrails_{name}")


gm = _helpers()

DEFAULT_PREFIX = "itrails"
DEFAULT_OUTPUT_DIR = "steps/itrails"

#: Steps whose gwf options can be set under `resources`.
STEPS = ("vcf2maf", "split", "optimize", "viterbi", "posterior", "concat")

#: Default gwf options per step. In windowed mode the decode (and, with
#: fit: window, optimize) options apply to each per-window target.
DEFAULT_RESOURCES = {
    "vcf2maf": {"cores": 1, "memory": "16g", "walltime": "24:00:00"},
    "split": {"cores": 1, "memory": "8g", "walltime": "4:00:00"},
    "optimize": {"cores": 32, "memory": "64g", "walltime": "24:00:00"},
    "viterbi": {"cores": 8, "memory": "32g", "walltime": "12:00:00"},
    "posterior": {"cores": 8, "memory": "32g", "walltime": "12:00:00"},
    "concat": {"cores": 1, "memory": "8g", "walltime": "4:00:00"},
}

_RESOURCES = {
    "type": "object", "additionalProperties": False,
    "description": "gwf options (cores, memory, walltime, ...) per step: "
                   + ", ".join((*STEPS, "notebooks")),
    "properties": {step: gm.RESOURCES_SCHEMA for step in (*STEPS, "notebooks")},
}

_STRINGS = {"type": "array", "items": {"type": "string"}}

#: The module's configuration: module-wide defaults and one entry per
#: analysis. Every key has a description; defaults are filled in.
SCHEMA = {
    "type": "object",
    "required": ["analyses"],
    "additionalProperties": False,
    "properties": {
        "window_size": {
            "type": ["integer", "null"], "minimum": 1, "default": None,
            "description": "default window size in reference bases for all "
                           "analyses; empty: no windows",
        },
        "fit": {
            "enum": ["genome", "window"], "default": "genome",
            "description": "default for windowed analyses: one model for the "
                           "whole alignment (genome) or one per window (window)",
        },
        "resources": _RESOURCES,
        "notebooks": gm.NOTEBOOKS_SCHEMA,
        "analyses": {
            "type": "array", "minItems": 1,
            "items": {
                "type": "object",
                "required": ["name", "config"],
                "additionalProperties": False,
                "properties": {
                    "name": {
                        "type": "string", "pattern": r"^[A-Za-z0-9_.-]+$",
                        "description": "label used in target names and as "
                                       "the output folder",
                    },
                    "config": {
                        "type": "string",
                        "description": "itrails-optimize YAML config",
                    },
                    "maf": {
                        "type": "string",
                        "description": "MAF alignment of A, B, C and an "
                                       "outgroup (give maf or vcf)",
                    },
                    "vcf": {
                        "type": ["string", "array"], "items": {"type": "string"},
                        "minItems": 1,
                        "description": "phased (g)VCF file(s), all called "
                                       "against the same reference (give maf "
                                       "or vcf)",
                    },
                    "fasta": {
                        "type": "string",
                        "description": "with vcf: the reference FASTA; optional "
                                       "for all-sites genome VCFs",
                    },
                    "samples": {
                        **_STRINGS, "minItems": 4,
                        "description": "with vcf: 4 sample IDs in the order A, "
                                       "B, C, outgroup; REF is the reference",
                    },
                    "block_size": {
                        "type": "integer", "minimum": 1,
                        "description": "with vcf: MAF block length in "
                                       "reference bases (default 1000000)",
                    },
                    "regions": {
                        **_STRINGS,
                        "description": "with vcf: contigs to analyse "
                                       "(default: all)",
                    },
                    "haplotype": {
                        "type": "integer", "minimum": 1,
                        "description": "with vcf: 1-based haplotype to extract "
                                       "(default 1)",
                    },
                    "mask_uncovered": {
                        "type": "boolean",
                        "description": "with vcf: positions without a record "
                                       "become N (default true); false for "
                                       "plain VCFs (needs fasta)",
                    },
                    "reference": {
                        "type": "string",
                        "description": "species that polarizes decode "
                                       "coordinates and defines windows",
                    },
                    "window_size": {
                        "type": ["integer", "null"], "minimum": 1,
                        "description": "window size for this analysis",
                    },
                    "fit": {
                        "enum": ["genome", "window"],
                        "description": "fit for this analysis",
                    },
                    "species": {
                        **_STRINGS,
                        "description": "windowed mode: drop MAF blocks missing "
                                       "any of these (set it to the config's "
                                       "species_list)",
                    },
                    "resources": _RESOURCES,
                },
            },
        },
    },
}


# ---------------------------------------------------------------------------
# Window index (read at workflow-definition time)
# ---------------------------------------------------------------------------

def _read_fai(fai_path):
    """[(contig, length)] in file order from a samtools faidx index."""
    contigs = []
    with open(fai_path) as f:
        for line in f:
            if line.strip():
                fields = line.split("\t")
                contigs.append((fields[0], int(fields[1])))
    return contigs


def _windows_from_lengths(contigs, block_size, window_size, bin_species):
    """
    Window index for a VCF-derived alignment, computed from contig lengths
    alone: vcf_to_maf writes blocks of `block_size` tiling every contig, so
    the windows the split will produce are known before the MAF exists.
    Mirrors scripts/split_maf.py binning (blocks assigned by start).
    """
    label = _script_module("split_maf").window_label
    windows = []
    for contig, length in contigs:
        chrom = f"{bin_species}.{contig}"
        bins = {}
        for start in range(0, length, block_size):
            bins[start // window_size] = bins.get(start // window_size, 0) + 1
        for bin_idx in sorted(bins):
            windows.append({"label": label(len(windows)), "chrom": chrom,
                            "start": bin_idx * window_size,
                            "end": (bin_idx + 1) * window_size,
                            "n_blocks": bins[bin_idx]})
    return windows


def _window_index(maf_path, window_size, reference, species, cache_dir):
    """
    Windows of `maf_path` as [{'label', 'chrom', 'start', 'end', 'n_blocks'}],
    computed with the binning code in scripts/split_maf.py. The scan reads the
    whole alignment, so the result is cached in cache_dir keyed on the file's
    size and mtime: repeated `gwf status` calls don't rescan a large MAF.
    """
    stat = os.stat(maf_path)
    key = {"maf": os.path.abspath(maf_path), "size": stat.st_size,
           "mtime_ns": stat.st_mtime_ns, "window_size": window_size,
           "reference": reference, "species": list(species) if species else None}
    cache_file = os.path.join(cache_dir, ".window_index.json")
    try:
        with open(cache_file) as f:
            cached = json.load(f)
        if cached.get("key") == key:
            return cached["windows"]
    except (OSError, ValueError):
        pass

    module = _script_module("split_maf")
    blocks = module.scan_blocks(maf_path, reference=reference, species=species)
    windows = [{"label": w["label"], "chrom": w["chrom"], "start": w["start"],
                "end": w["end"], "n_blocks": len(w["blocks"])}
               for w in module.assign_windows(blocks, window_size)]
    try:
        os.makedirs(cache_dir, exist_ok=True)
        with open(cache_file, "w") as f:
            json.dump({"key": key, "windows": windows}, f)
    except OSError:
        pass
    return windows


# ---------------------------------------------------------------------------
# Target templates
# ---------------------------------------------------------------------------

def vcf_to_maf(m, vcf_paths, fasta_path, samples, output_path, options,
               block_size=1_000_000, regions=None, haplotype=1,
               mask_uncovered=True):
    """
    Build the four-species MAF from phased (g)VCFs with
    scripts/vcf_to_maf.py: one haplotype per sample, variant alleles written
    onto the reference sequence, blocks of `block_size` reference bases.
    With `fasta_path=None`, sequences are reconstructed from the VCF records
    alone (all-sites genome VCFs; uncalled positions become N). The reserved
    sample name REF stands for the reference sequence.
    """
    script = m.script("vcf_to_maf.py")
    inputs = {"vcf": list(vcf_paths)}
    if fasta_path:
        inputs["fasta"] = fasta_path
    fasta_flag = f"--fasta {fasta_path}" if fasta_path else ""
    regions_flag = f"--regions {' '.join(regions)}" if regions else ""
    mask_flag = "" if mask_uncovered else "--no-mask-uncovered"
    spec = f"""
{m.stamp(script)}
set -euo pipefail
mkdir -p {os.path.dirname(output_path)}
{m.run} python {script} {' '.join(vcf_paths)} \\
    {fasta_flag} --samples {' '.join(samples)} \\
    --output {output_path}.tmp --block-size {block_size} \\
    --haplotype {haplotype} {regions_flag} {mask_flag}
mv {output_path}.tmp {output_path}
"""
    return AnonymousTarget(inputs=inputs, outputs={"maf": output_path},
                           options=options, spec=spec, working_dir=m.workdir)


def split_maf(m, maf_path, split_dir, window_size, window_mafs, options,
              reference=None, species=None):
    """
    Split a MAF alignment into fixed-size windows at block boundaries with
    scripts/split_maf.py. `window_mafs` is the list of files the split will
    produce, precomputed at workflow-definition time by _window_index with
    the same binning code the script uses.
    """
    script = m.script("split_maf.py")
    outputs = {
        "windows": list(window_mafs),
        "manifest": f"{split_dir}/windows.tsv",
        "blocks": f"{split_dir}/blocks.tsv",
    }
    tmp = f"{split_dir}/.tmp"
    reference_flag = f"--reference {reference}" if reference else ""
    species_flag = f"--species {' '.join(species)}" if species else ""
    spec = f"""
{m.stamp(script)}
set -euo pipefail
rm -rf {tmp}
mkdir -p {tmp}
{m.run} python {script} {maf_path} --window-size {window_size} \\
    --output-dir {tmp} {reference_flag} {species_flag}
mv {tmp}/* {split_dir}/
rmdir {tmp}
"""
    return AnonymousTarget(inputs={"maf": maf_path}, outputs=outputs,
                           options=options, spec=spec, working_dir=m.workdir)


def itrails_optimize(m, maf_path, config_path, output_prefix, options):
    """
    Fit the TRAILS coalescent HMM to a MAF alignment with itrails-optimize.

    itrails caps its internal `n_cpu` setting at the Slurm allocation, so
    `cores` is the effective parallelism regardless of the value in the
    config file.
    """
    outputs = {
        "best_model": f"{output_prefix}.best_model.yaml",
        "history": f"{output_prefix}.optimization_history.csv",
        "starting_params": f"{output_prefix}.starting_params.yaml",
    }
    # No temporary file here: itrails writes best_model.yaml at iteration zero
    # and updates it as the optimization improves, so partial files are
    # expected and failure detection is left to the backend's job status.
    # The config is an input rather than stamped: it may be made by an
    # upstream target, and a stamp of a file that does not exist yet would
    # change when it appears and rerun the (long) fit.
    spec = f"""
{m.stamp()}
set -euo pipefail
mkdir -p {os.path.dirname(output_prefix)}
{m.run} itrails-optimize {config_path} --input {maf_path} --output {output_prefix}
"""
    return AnonymousTarget(inputs={"maf": maf_path, "config": config_path},
                           outputs=outputs, options=options, spec=spec,
                           working_dir=m.workdir)


def _itrails_decode(m, kind, best_model_path, maf_path, output_prefix,
                    options, reference=None):
    outputs = {
        kind: f"{output_prefix}.{kind}.csv",
        "hidden_states": f"{output_prefix}.hidden_states.csv",
    }
    # itrails writes to a temporary prefix whose files are removed first: if
    # {prefix}.hidden_states.csv exists, itrails silently writes
    # hidden_states_2.csv instead, and a failed run must not leave outputs.
    tmp = f"{output_prefix}.tmp"
    reference_flag = f"--reference {reference}" if reference else ""
    spec = f"""
{m.stamp()}
set -euo pipefail
mkdir -p {os.path.dirname(output_prefix)}
rm -f {tmp}.{kind}.csv {tmp}.hidden_states.csv {tmp}.hidden_states_2.csv
{m.run} itrails-{kind} --config-file {best_model_path} --input {maf_path} \\
    --output {tmp} --n_cpu {options.get('cores', 1)} {reference_flag}
mv {tmp}.hidden_states.csv {outputs['hidden_states']}
mv {tmp}.{kind}.csv {outputs[kind]}
"""
    return AnonymousTarget(inputs={"best_model": best_model_path, "maf": maf_path},
                           outputs=outputs, options=options, spec=spec,
                           working_dir=m.workdir)


def itrails_viterbi(m, best_model_path, maf_path, output_prefix, options,
                    reference=None):
    """
    Decode the most likely hidden-state (gene-tree) sequence along the
    alignment with itrails-viterbi, using the fitted model.
    """
    return _itrails_decode(m, "viterbi", best_model_path, maf_path,
                           output_prefix, options, reference)


def itrails_posterior(m, best_model_path, maf_path, output_prefix, options,
                      reference=None):
    """
    Compute per-position posterior probabilities of every hidden state with
    itrails-posterior, using the fitted model.
    """
    return _itrails_decode(m, "posterior", best_model_path, maf_path,
                           output_prefix, options, reference)


def concat_windows(m, csv_paths, split_dir, decode_dir, suffix, output_path,
                   options):
    """
    Stack per-window decode CSVs into one genome-wide CSV with
    scripts/concat_windows.py, prefixing each row with window label,
    chromosome, block start coordinate and source-block index.
    """
    script = m.script("concat_windows.py")
    inputs = {"manifest": f"{split_dir}/windows.tsv",
              "blocks": f"{split_dir}/blocks.tsv",
              "csvs": list(csv_paths)}
    spec = f"""
{m.stamp(script)}
set -euo pipefail
mkdir -p {os.path.dirname(output_path)}
{m.run} python {script} --split-dir {split_dir} --decode-dir {decode_dir} \\
    --suffix {suffix} --output {output_path}.tmp
mv {output_path}.tmp {output_path}
"""
    return AnonymousTarget(inputs=inputs, outputs={"csv": output_path},
                           options=options, spec=spec, working_dir=m.workdir)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def _on_disk(m, path):
    """A configured path (relative to the workflow root) as a file path."""
    return path if os.path.isabs(path) else str(m.root / path)


def _vcf_windows(m, analysis, vcfs, samples, window_size, block_size):
    """Windows of a VCF analysis, from the FASTA index or the VCF headers."""
    name = analysis["name"]
    reference = analysis.get("reference")
    if analysis.get("fasta"):
        fai = f"{analysis['fasta']}.fai"
        if not os.path.exists(_on_disk(m, fai)):
            raise FileNotFoundError(
                f"analysis '{name}': windowed VCF analyses derive their window "
                f"boundaries from the FASTA index; create {fai} with "
                f"'samtools faidx {analysis['fasta']}'")
        contigs = _read_fai(_on_disk(m, fai))
        length_source = fai
    else:
        absent = [v for v in vcfs if not os.path.exists(_on_disk(m, v))]
        if absent:
            raise FileNotFoundError(
                f"analysis '{name}': windowed VCF analyses without a fasta "
                f"derive their window boundaries from the VCF headers, so the "
                f"files must exist when the workflow is defined; missing: "
                f"{absent}")
        try:
            contigs = _script_module("vcf_to_maf").vcf_contigs(
                [_on_disk(m, v) for v in vcfs])
        except ValueError as error:
            raise ValueError(f"analysis '{name}': {error}") from None
        length_source = "the VCF headers"
    regions = analysis.get("regions")
    if regions:
        known = {contig for contig, _ in contigs}
        unknown = [region for region in regions if region not in known]
        if unknown:
            raise ValueError(f"analysis '{name}': regions {unknown} not in "
                             f"{length_source}")
        contigs = [c for c in contigs if c[0] in set(regions)]
    no_length = [contig for contig, length in contigs if length is None]
    if no_length:
        raise ValueError(
            f"analysis '{name}': contig(s) {no_length} have no length in the "
            f"VCF headers; windowed VCF analyses without a fasta need length= "
            f"on every ##contig line")
    return _windows_from_lengths(contigs, block_size, window_size,
                                 reference or samples[0])


def build(gwf, config, *, prefix=DEFAULT_PREFIX, output_dir=DEFAULT_OUTPUT_DIR,
          run_prefix=None):
    """
    Add this module's targets to `gwf` and return them as
    {step: [target, ...]}, for parents to depend on by name.

    Steps and their named outputs (see docs/outputs.qmd):

    - `vcf2maf` (VCF input): `maf`
    - `split` (windowed): `windows` (list), `manifest`, `blocks`
    - `optimize`: `best_model`, `history`, `starting_params`
    - `viterbi`: `viterbi`, `hidden_states`
    - `posterior`: `posterior`, `hidden_states`
    - `concat_viterbi`, `concat_posterior` (windowed): `csv`
    - `notebooks`: `notebook`, the module's standard notebooks

    Target names are `{prefix}_{step}_{name}`, with `_{window}` appended for
    per-window targets. `config` is the module's section of analyses.yml
    (see SCHEMA). `run_prefix` replaces the command prefix that runs the
    tools in this module's pixi `tool` environment.

    Windowed analyses of a `maf` read the alignment when the workflow is
    defined, to find the window boundaries (cached by file size and mtime),
    so the MAF must exist by then. VCF analyses take the boundaries from the
    FASTA index or the VCF headers instead.
    """
    m = gm.Module(COMPONENT_DIR, gwf, config, SCHEMA, prefix=prefix,
                  output_dir=output_dir, run_prefix=run_prefix)
    targets = defaultdict(list)

    def resources(step, analysis):
        return m.resources(step, analysis, **DEFAULT_RESOURCES[step])

    for analysis in m.config["analyses"]:
        name = analysis["name"]
        step_dir = {step: m.path(name, step)
                    for step in ("alignment", "split", "optimize", "viterbi",
                                 "posterior", "concat")}
        reference = analysis.get("reference")

        if ("maf" in analysis) == ("vcf" in analysis):
            raise gm.ConfigError(f"analysis '{name}': give exactly one of 'maf' "
                                 f"(alignment) or 'vcf' (phased (g)VCF input)")

        samples = None
        block_size = analysis.get("block_size", 1_000_000)
        if "vcf" in analysis:
            vcfs = analysis["vcf"]
            vcfs = [vcfs] if isinstance(vcfs, str) else list(vcfs)
            samples = analysis.get("samples")
            if not samples or len(samples) != 4:
                raise gm.ConfigError(
                    f"analysis '{name}': VCF input needs 'samples': exactly 4 "
                    f"sample IDs in species order A, B, C, outgroup")
            if not analysis.get("fasta") and analysis.get("mask_uncovered") is False:
                raise gm.ConfigError(
                    f"analysis '{name}': mask_uncovered: false needs 'fasta' "
                    f"(without the reference there is nothing to fill "
                    f"uncovered positions with)")
            if reference is not None and reference not in samples:
                raise gm.ConfigError(
                    f"analysis '{name}': with VCF input, 'reference' must be "
                    f"one of the samples, got {reference!r}")
            vcf2maf = gwf.target_from_template(
                m.target_name("vcf2maf", name),
                vcf_to_maf(m, vcfs, analysis.get("fasta"), samples,
                           f"{step_dir['alignment']}/{name}.maf",
                           resources("vcf2maf", analysis),
                           block_size=block_size,
                           regions=analysis.get("regions"),
                           haplotype=analysis.get("haplotype", 1),
                           mask_uncovered=analysis.get("mask_uncovered", True)))
            targets["vcf2maf"].append(vcf2maf)
            maf = vcf2maf.outputs["maf"]
        else:
            maf = analysis["maf"]

        window_size = analysis.get("window_size", m.config["window_size"])

        def notebooks(windows, best_model, decoded, analysis=analysis):
            targets["notebooks"] += m.notebooks(analysis, {
                "nb01_summary.ipynb": {"model": analysis["config"], "windows": windows,
                                       "best_model": best_model, **decoded},
            }, memory="4g", walltime="00:30:00")

        if not window_size:
            # one optimize and one decode pair on the whole alignment
            optimize = gwf.target_from_template(
                m.target_name("optimize", name),
                itrails_optimize(m, maf, analysis["config"],
                                 f"{step_dir['optimize']}/{name}",
                                 resources("optimize", analysis)))
            targets["optimize"].append(optimize)
            best_model = optimize.outputs["best_model"]
            decoded = {}
            for kind, template in (("viterbi", itrails_viterbi),
                                   ("posterior", itrails_posterior)):
                decode = gwf.target_from_template(
                    m.target_name(kind, name),
                    template(m, best_model, maf, f"{step_dir[kind]}/{name}",
                             resources(kind, analysis), reference=reference))
                targets[kind].append(decode)
                decoded[kind] = decode.outputs[kind]
            notebooks(None, best_model, decoded)
            continue

        # windowed mode
        fit = analysis.get("fit", m.config["fit"])
        species = analysis.get("species") or samples
        if samples is not None:
            windows = _vcf_windows(m, analysis, vcfs, samples, window_size,
                                   block_size)
        else:
            if not os.path.exists(_on_disk(m, maf)):
                raise FileNotFoundError(
                    f"analysis '{name}': windowed analyses derive their window "
                    f"boundaries from the alignment when the workflow is "
                    f"defined, so the MAF must already exist; {maf} not found. "
                    f"If an upstream target produces it, run that first.")
            windows = _window_index(_on_disk(m, maf), window_size, reference,
                                    species, _on_disk(m, step_dir["split"]))
        if not windows:
            raise ValueError(f"analysis '{name}': no alignment blocks with the "
                             f"binning species found in {maf}")

        split = gwf.target_from_template(
            m.target_name("split", name),
            split_maf(m, maf, step_dir["split"], window_size,
                      [f"{step_dir['split']}/{w['label']}.maf" for w in windows],
                      resources("split", analysis),
                      reference=reference, species=species))
        targets["split"].append(split)
        window_maf = dict(zip((w["label"] for w in windows),
                              split.outputs["windows"]))

        if fit == "genome":
            optimize = gwf.target_from_template(
                m.target_name("optimize", name),
                itrails_optimize(m, maf, analysis["config"],
                                 f"{step_dir['optimize']}/{name}",
                                 resources("optimize", analysis)))
            targets["optimize"].append(optimize)
            best_model = {label: optimize.outputs["best_model"]
                          for label in window_maf}
        else:
            best_model = {}
            for label in window_maf:
                optimize = gwf.target_from_template(
                    m.target_name("optimize", name, label),
                    itrails_optimize(m, window_maf[label], analysis["config"],
                                     f"{step_dir['optimize']}/{label}",
                                     resources("optimize", analysis)))
                targets["optimize"].append(optimize)
                best_model[label] = optimize.outputs["best_model"]

        decode_csvs = {"viterbi": [], "posterior": []}
        for label in window_maf:
            for kind, template in (("viterbi", itrails_viterbi),
                                   ("posterior", itrails_posterior)):
                decode = gwf.target_from_template(
                    m.target_name(kind, name, label),
                    template(m, best_model[label], window_maf[label],
                             f"{step_dir[kind]}/{label}",
                             resources(kind, analysis), reference=reference))
                targets[kind].append(decode)
                decode_csvs[kind].append(decode.outputs[kind])

        decoded = {}
        for kind in ("viterbi", "posterior"):
            concat = gwf.target_from_template(
                m.target_name(f"concat_{kind}", name),
                concat_windows(m, decode_csvs[kind], step_dir["split"],
                               step_dir[kind], f".{kind}.csv",
                               f"{step_dir['concat']}/{name}.{kind}.csv",
                               resources("concat", analysis)))
            targets[f"concat_{kind}"].append(concat)
            decoded[kind] = concat.outputs["csv"]
        notebooks(split.outputs["manifest"],
                  best_model if fit == "window" else optimize.outputs["best_model"], decoded)

    return dict(targets)


# ---------------------------------------------------------------------------
# Earlier interface
# ---------------------------------------------------------------------------

_OPTION_KEYS = {f"{step}_options": step for step in STEPS}


def itrails_workflow(gwf=None, analyses=None, output_dir=DEFAULT_OUTPUT_DIR,
                     account=None, run_prefix=None, window_size=None,
                     fit="genome", optimize_options=None, viterbi_options=None,
                     posterior_options=None, split_options=None,
                     concat_options=None, vcf2maf_options=None):
    """
    Add iTRAILS targets to a gwf workflow and return (gwf, targets).

    The interface of earlier versions, kept for parent projects that call it
    from their own workflow.py: it builds a configuration for `build()`.
    `*_options` arguments, and `*_options` keys in an analysis, become
    `resources` for that step; `account` is added to every step's options.
    New parent projects list the module in their analyses.yml instead (see
    docs/submodule.qmd).
    """
    if gwf is None:
        from gwf import Workflow
        gwf = Workflow(working_dir=os.getcwd())
    step_options = {"optimize": optimize_options, "viterbi": viterbi_options,
                    "posterior": posterior_options, "split": split_options,
                    "concat": concat_options, "vcf2maf": vcf2maf_options}
    resources = {}
    for step in STEPS:
        options = dict(step_options[step] or {})
        if account is not None:
            options["account"] = account
        if options:
            resources[step] = options
    converted = []
    for analysis in analyses or []:
        analysis = dict(analysis)
        own = {}
        for key, step in _OPTION_KEYS.items():
            if key in analysis:
                own[step] = analysis.pop(key) or {}
        if own:
            analysis["resources"] = {**analysis.get("resources", {}), **own}
        converted.append(analysis)
    config = {"window_size": window_size, "fit": fit, "analyses": converted,
              "notebooks": False}
    if resources:
        config["resources"] = resources
    targets = build(gwf, config, prefix=DEFAULT_PREFIX, output_dir=output_dir,
                    run_prefix=run_prefix)
    return gwf, defaultdict(list, targets)
