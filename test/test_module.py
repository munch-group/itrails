"""
Tests for the module's configuration and targets, and for _gwfmodule.

They build the workflow in a temporary folder (nothing runs). Run them with
`pixi run test`.
"""

import contextlib
import importlib.util
import sys
import warnings
from pathlib import Path

import pytest
import yaml
from gwf import Workflow

ROOT = Path(__file__).parent.parent.resolve()
SMALL_MAF = ROOT / "test/smoke/small.maf"
CONFIG = ROOT / "config/example.yaml"
SPECIES = ["hg38", "panTro5", "gorGor5", "ponAbe2"]


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


ENTRY = _load(ROOT / "itrails_workflow.py", "_test_entry")
gm = ENTRY.gm


@pytest.fixture(autouse=True)
def allow_dirty(monkeypatch):
    # Tests run on working trees with uncommitted changes.
    monkeypatch.setenv(gm.ALLOW_DIRTY_VAR, "1")


@contextlib.contextmanager
def _nowarn():
    # e.g. "tool environment not installed" in a fresh checkout
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield


def section(*analyses, **module_keys):
    return {**module_keys, "analyses": list(analyses)}


def maf_analysis(name="a", **keys):
    return {"name": name, "maf": str(SMALL_MAF), "config": str(CONFIG), **keys}


def build(tmp_path, config, **kwargs):
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        targets = ENTRY.build(gwf, config, prefix="itrails",
                              output_dir="steps/itrails", **kwargs)
    return gwf, targets


def yaml_section(path):
    config = yaml.safe_load(path.read_text())
    sec = dict(config["modules"]["itrails"])
    for key in ("path", "output_dir", "run_prefix"):
        sec.pop(key, None)
    return sec


# -- configuration files -------------------------------------------------

@pytest.mark.parametrize("path", ["analyses.yml", "test/smoke/analyses.yml"])
def test_configuration_files_are_valid(path):
    gm.validate(yaml_section(ROOT / path), ENTRY.SCHEMA)


def test_unknown_key_is_rejected(tmp_path):
    with pytest.raises(gm.ConfigError, match="unknown key 'windowsize'"):
        build(tmp_path, section(maf_analysis(windowsize=5)))


def test_old_option_keys_are_rejected_in_yaml(tmp_path):
    # analyses.yml uses resources: {optimize: ...}; *_options only in the
    # itrails_workflow() interface
    with pytest.raises(gm.ConfigError, match="unknown key 'optimize_options'"):
        build(tmp_path, section(maf_analysis(optimize_options={"cores": 2})))


def test_duplicate_analysis_names_are_rejected(tmp_path):
    with pytest.raises(gm.ConfigError, match="unique"):
        build(tmp_path, section(maf_analysis(), maf_analysis()))


def test_maf_or_vcf_is_required(tmp_path):
    with pytest.raises(gm.ConfigError, match="exactly one of 'maf'"):
        build(tmp_path, section({"name": "a", "config": str(CONFIG)}))
    with pytest.raises(gm.ConfigError, match="exactly one of 'maf'"):
        build(tmp_path, section(maf_analysis(vcf="x.vcf.gz",
                                             samples=SPECIES)))


# -- targets -------------------------------------------------------------

def test_unwindowed_targets(tmp_path):
    gwf, targets = build(tmp_path, section(maf_analysis()))
    assert set(targets) == {"optimize", "viterbi", "posterior"}
    assert set(gwf.targets) == {"itrails_optimize_a", "itrails_viterbi_a",
                                "itrails_posterior_a"}
    optimize = targets["optimize"][0]
    assert optimize.outputs["best_model"] == "steps/itrails/a/optimize/a.best_model.yaml"
    assert targets["viterbi"][0].inputs["best_model"] == optimize.outputs["best_model"]
    assert targets["posterior"][0].outputs["posterior"] == \
        "steps/itrails/a/posterior/a.posterior.csv"


def test_outputs_are_under_output_dir(tmp_path):
    gwf, targets = build(tmp_path, section(maf_analysis(window_size=20000)))
    for target in gwf.targets.values():
        assert target.working_dir == str(tmp_path)
        for path in target.flattened_outputs():
            assert (tmp_path / path).resolve().is_relative_to(
                (tmp_path / "steps/itrails").resolve())


def test_windowed_targets(tmp_path):
    gwf, targets = build(tmp_path, section(maf_analysis(window_size=20000,
                                                        species=SPECIES)))
    assert {k: len(v) for k, v in targets.items()} == {
        "split": 1, "optimize": 1, "viterbi": 2, "posterior": 2,
        "concat_viterbi": 1, "concat_posterior": 1}
    split = targets["split"][0]
    assert split.outputs["windows"] == ["steps/itrails/a/split/w0000.maf",
                                        "steps/itrails/a/split/w0001.maf"]
    assert "itrails_viterbi_a_w0001" in gwf.targets
    assert "--species hg38 panTro5 gorGor5 ponAbe2" in split.spec
    concat = targets["concat_viterbi"][0]
    assert concat.outputs["csv"] == "steps/itrails/a/concat/a.viterbi.csv"
    # the window index is cached next to the split outputs
    assert (tmp_path / "steps/itrails/a/split/.window_index.json").exists()


def test_fit_per_window(tmp_path):
    gwf, targets = build(tmp_path, section(maf_analysis(window_size=20000),
                                           fit="window"))
    assert [t.name for t in targets["optimize"]] == [
        "itrails_optimize_a_w0000", "itrails_optimize_a_w0001"]
    assert targets["optimize"][1].inputs["maf"] == "steps/itrails/a/split/w0001.maf"


def test_module_window_size_default_and_override(tmp_path):
    gwf, targets = build(tmp_path, section(
        maf_analysis("windowed"), maf_analysis("whole", window_size=None),
        window_size=20000))
    assert [t.name for t in targets["split"]] == ["itrails_split_windowed"]
    assert "itrails_optimize_whole" in gwf.targets


def test_windowed_maf_must_exist(tmp_path):
    with pytest.raises(FileNotFoundError, match="must already exist"):
        build(tmp_path, section({"name": "a", "maf": "missing.maf",
                                 "config": str(CONFIG), "window_size": 1000}))


def test_resources(tmp_path):
    gwf, targets = build(tmp_path, section(
        maf_analysis(resources={"viterbi": {"cores": 3}}),
        resources={"viterbi": {"memory": "5g"}, "optimize": {"cores": 64}}))
    viterbi = targets["viterbi"][0]
    assert viterbi.options["cores"] == 3 and viterbi.options["memory"] == "5g"
    assert "--n_cpu 3 " in viterbi.spec
    assert targets["optimize"][0].options["cores"] == 64
    assert targets["posterior"][0].options == ENTRY.DEFAULT_RESOURCES["posterior"]


# -- specs ---------------------------------------------------------------

def test_specs_run_in_tool_env_and_are_stamped(tmp_path):
    gwf, targets = build(tmp_path, section(maf_analysis(window_size=20000)))
    for target in gwf.targets.values():
        assert "run --frozen" in target.spec and "-e tool" in target.spec
        assert "pixi.lock sha256" in target.spec
    assert "split_maf.py sha256" in targets["split"][0].spec
    assert "concat_windows.py sha256" in targets["concat_viterbi"][0].spec
    assert targets["optimize"][0].inputs["config"] == str(CONFIG)


def test_specs_do_not_depend_on_location(tmp_path):
    # Specs must not contain the absolute path of the project, or gwf would
    # rerun everything when the project is moved or cloned elsewhere.
    maf = tmp_path / "small.maf"
    maf.write_bytes(SMALL_MAF.read_bytes())
    (tmp_path / "config.yaml").write_bytes(CONFIG.read_bytes())
    gwf, targets = build(tmp_path, section(
        {"name": "a", "maf": "small.maf", "config": "config.yaml",
         "window_size": 20000}))
    for target in gwf.targets.values():
        assert str(tmp_path) not in target.spec


def test_decoding_moves_outputs_into_place(tmp_path):
    gwf, targets = build(tmp_path, section(maf_analysis()))
    spec = targets["viterbi"][0].spec
    assert "--output steps/itrails/a/viterbi/a.tmp" in spec
    assert spec.rstrip().endswith(
        "mv steps/itrails/a/viterbi/a.tmp.viterbi.csv steps/itrails/a/viterbi/a.viterbi.csv")


# -- VCF input -----------------------------------------------------------

def vcf_analysis(tmp_path, **keys):
    (tmp_path / "ref.fa.fai").write_text("chr1\t2500000\t6\t60\t61\nchr2\t900000\t1\t60\t61\n")
    return {"name": "v", "vcf": "calls.vcf.gz", "fasta": "ref.fa",
            "samples": ["s1", "s2", "s3", "REF"], "config": "config.yaml", **keys}


def test_vcf_input(tmp_path):
    gwf, targets = build(tmp_path, section(vcf_analysis(tmp_path)))
    vcf2maf = targets["vcf2maf"][0]
    assert vcf2maf.name == "itrails_vcf2maf_v"
    assert vcf2maf.inputs == {"vcf": ["calls.vcf.gz"], "fasta": "ref.fa"}
    assert targets["optimize"][0].inputs["maf"] == vcf2maf.outputs["maf"]
    assert "vcf_to_maf.py sha256" in vcf2maf.spec


def test_windowed_vcf_input_uses_fasta_index(tmp_path):
    gwf, targets = build(tmp_path, section(vcf_analysis(
        tmp_path, window_size=2_000_000, regions=["chr1"])))
    # chr1 is 2.5 Mb in 1 Mb blocks: two 2 Mb windows
    assert len(targets["split"][0].outputs["windows"]) == 2
    assert "--species s1 s2 s3 REF" in targets["split"][0].spec


def test_vcf_input_checks(tmp_path):
    with pytest.raises(gm.ConfigError, match="needs at least 4"):
        build(tmp_path, section(vcf_analysis(tmp_path, samples=["a", "b"])))
    with pytest.raises(gm.ConfigError, match="exactly 4"):
        build(tmp_path, section(vcf_analysis(tmp_path, samples=list("abcde"))))
    with pytest.raises(gm.ConfigError, match="one of the samples"):
        build(tmp_path, section(vcf_analysis(tmp_path, reference="hg38")))
    with pytest.raises(gm.ConfigError, match="needs 'fasta'"):
        a = vcf_analysis(tmp_path, mask_uncovered=False)
        del a["fasta"]
        build(tmp_path, section(a))
    with pytest.raises(FileNotFoundError, match="samtools faidx"):
        build(tmp_path, section(vcf_analysis(tmp_path, window_size=10,
                                             fasta="other.fa")))


# -- the earlier itrails_workflow() interface ----------------------------

def test_itrails_workflow_interface(tmp_path):
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        gwf, targets = ENTRY.itrails_workflow(
            gwf=gwf, account="proj",
            analyses=[dict(name="primates", maf=str(SMALL_MAF), config=str(CONFIG),
                           window_size=20000,
                           viterbi_options={"cores": 2})],
            optimize_options={"cores": 64}, output_dir="steps/it")
    # target names and output paths as in earlier versions
    assert "itrails_optimize_primates" in gwf.targets
    assert "itrails_concat_viterbi_primates" in gwf.targets
    assert targets["concat_viterbi"][0].outputs["csv"] == \
        "steps/it/primates/concat/primates.viterbi.csv"
    assert targets["optimize"][0].options["cores"] == 64
    assert targets["optimize"][0].options["account"] == "proj"
    assert targets["viterbi"][0].options["cores"] == 2
    assert targets["vcf2maf"] == []  # missing steps are empty lists


# -- records -------------------------------------------------------------

def test_records_are_written(tmp_path):
    build(tmp_path, section(maf_analysis()))
    out = tmp_path / "steps/itrails"
    assert (out / "config.yml").exists()
    assert (out / "provenance.json").exists()
    history = (out / "provenance-history.jsonl").read_text().splitlines()
    build(tmp_path, section(maf_analysis()))  # unchanged: no new history line
    assert (out / "provenance-history.jsonl").read_text().splitlines() == history


# -- _gwfmodule (template) -----------------------------------------------

def test_validate_fills_defaults_and_reports_all_errors():
    schema = {"type": "object", "required": ["a"],
              "properties": {"a": {"type": "integer", "minimum": 1},
                             "b": {"type": "string", "default": "x"}},
              "additionalProperties": False}
    assert gm.validate({"a": 2}, schema) == {"a": 2, "b": "x"}
    with pytest.raises(gm.ConfigError) as e:
        gm.validate({"a": 0, "c": 1}, schema)
    assert "less than 1" in str(e.value) and "unknown key 'c'" in str(e.value)
    with pytest.raises(gm.ConfigError, match="expected integer"):
        gm.validate({"a": True}, schema)


def test_write_if_changed(tmp_path):
    p = tmp_path / "f.txt"
    assert gm.write_if_changed(p, "a")
    assert not gm.write_if_changed(p, "a")
    assert gm.write_if_changed(p, "b")


def test_stamp_changes_with_content(tmp_path):
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        m = gm.Module(ROOT, gwf, {}, {"type": "object"}, prefix="x", output_dir="out")
    f = tmp_path / "script.py"
    f.write_text("print(1)")
    before = m.stamp(f)
    f.write_text("print(2)")
    assert m.stamp(f) != before


def test_dirty_repository_is_refused(monkeypatch):
    monkeypatch.delenv(gm.ALLOW_DIRTY_VAR)
    with pytest.raises(gm.DirtyRepositoryError):
        gm._check_clean("Module x", {"dirty": True, "changes": [" M file.py"]})
    gm._check_clean("Module x", {"dirty": False, "changes": []})


def test_target_name_is_valid():
    assert gm.target_name("my-mod", "gc", "a b") == "my_mod_gc_a_b"
    assert gm.target_name("1x") == "_1x"


def test_workflow_from_yaml_with_references(tmp_path):
    # a second use of the module decodes the first one's alignment
    (tmp_path / "analyses.yml").write_text(yaml.safe_dump({
        "account": "proj",
        "modules": {
            "first": {"path": str(ROOT), "analyses": [maf_analysis("a")]},
            "second": {"path": str(ROOT), "analyses": [
                {"name": "b", "maf": "@first:optimize/a:best_model",
                 "config": str(CONFIG)}]},
        }}))
    with _nowarn():
        gwf, targets = gm.workflow_from_yaml(tmp_path / "analyses.yml")
    best_model = targets["first"]["optimize"][0].outputs["best_model"]
    assert best_model == "steps/first/a/optimize/a.best_model.yaml"
    assert targets["second"]["optimize"][0].inputs["maf"] == best_model
    assert "first_optimize_a" in gwf.targets and "second_viterbi_b" in gwf.targets
    assert gwf.defaults["account"] == "proj"


def test_workflow_from_yaml_with_root(tmp_path):
    # the smoke-run configuration lives in a subfolder (GWF_ANALYSES), but its
    # paths are relative to the workflow folder
    (tmp_path / "smoke").mkdir()
    (tmp_path / "smoke/analyses.yml").write_text(yaml.safe_dump({
        "modules": {"m": {"path": str(ROOT), "output_dir": "steps/m",
                          "analyses": [maf_analysis()]}}}))
    with _nowarn():
        gwf, targets = gm.workflow_from_yaml(tmp_path / "smoke/analyses.yml",
                                             root=tmp_path)
    assert gwf.working_dir == str(tmp_path)
    assert (tmp_path / "steps/m/provenance.json").exists()


def test_bad_reference_is_reported():
    with pytest.raises(gm.ConfigError, match="no module"):
        gm.resolve_refs("@nope:gc", {})
    assert gm.resolve_refs("@@literal", {}) == "@literal"
