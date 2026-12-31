"""
Tests for the module's configuration and targets, and for _gwfmodule.

They build the workflow in a temporary folder (nothing runs). Run them with
`pixi run test`.
"""

import contextlib
import importlib.util
import json
import os
import subprocess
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


def example_section():
    return section(maf_analysis(), maf_analysis("b", window_size=20000))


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
    assert set(targets) == {"optimize", "viterbi", "posterior", "notebooks"}
    assert set(gwf.targets) == {"itrails_optimize_a", "itrails_viterbi_a",
                                "itrails_posterior_a", "itrails_notebooks_a_nb01_summary"}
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
        "concat_viterbi": 1, "concat_posterior": 1, "notebooks": 1}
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
        if target in targets["notebooks"]:
            continue  # they have an environment of their own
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


def summary_params(tmp_path, analysis="a"):
    return json.loads((tmp_path / f"steps/itrails/notebooks/{analysis}/nb01_summary.json")
                      .read_text())


def test_summary_notebook(tmp_path):
    gwf, targets = build(tmp_path, section(maf_analysis()))
    assert [t.name for t in targets["notebooks"]] == ["itrails_notebooks_a_nb01_summary"]
    inputs = summary_params(tmp_path)["inputs"]
    assert inputs["model"] == str(CONFIG) and inputs["windows"] is None
    assert inputs["best_model"] == targets["optimize"][0].outputs["best_model"]
    assert inputs["viterbi"] == targets["viterbi"][0].outputs["viterbi"]
    assert not build(tmp_path, section(maf_analysis(), notebooks=False))[1]["notebooks"]


def test_summary_notebook_of_windows(tmp_path):
    gwf, targets = build(tmp_path, section(maf_analysis(window_size=20000)))
    inputs = summary_params(tmp_path)["inputs"]
    assert inputs["windows"] == targets["split"][0].outputs["manifest"]
    assert inputs["posterior"] == targets["concat_posterior"][0].outputs["csv"]
    assert inputs["best_model"] == targets["optimize"][0].outputs["best_model"]
    build(tmp_path, section(maf_analysis(window_size=20000, fit="window")))
    assert set(summary_params(tmp_path)["inputs"]["best_model"]) == {"w0000", "w0001"}


# A module whose targets follow from a table, and a project step that makes
# the table: what Module.table is for.
TABLE_MODULE = """
import importlib.util
from pathlib import Path

from gwf import AnonymousTarget

HERE = Path(__file__).parent.resolve()
spec = importlib.util.spec_from_file_location("_gm_of_" + HERE.name, {helpers!r})
gm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gm)


def build(gwf, config, *, prefix, output_dir, run_prefix=None):
    m = gm.Module(HERE, gwf, config, {{"type": "object"}}, prefix=prefix,
                  output_dir=output_dir, run_prefix="")

    def target(step, name, inputs, output):
        return gwf.target_from_template(m.target_name(step, name), AnonymousTarget(
            inputs=inputs, outputs={{"out": m.path(output)}}, options={{}}, spec="",
            working_dir=m.workdir))

    if "record" in m.config:
        return {{"table": [target("table", "all", [m.config["record"]], "table.txt")]}}
    targets = {{}}
    for a in m.config["analyses"]:
        rows = m.table(a["table"], read=lambda p: Path(p).read_text().split(),
                       analysis=a["name"])
        for row in rows or []:
            targets.setdefault("row", []).append(
                target("row", f"{{a['name']}}_{{row}}", [a["table"]], f"{{a['name']}}/{{row}}"))
    return targets
"""


@pytest.fixture
def tables(tmp_path):
    """Defines a workflow of such modules; returns ({module: targets}, warnings)."""
    for name in ("maker", "user"):
        (tmp_path / name).mkdir()
        (tmp_path / name / f"{name}_workflow.py").write_text(
            TABLE_MODULE.format(helpers=str(ROOT / "_gwfmodule.py")))
    (tmp_path / "record.txt").write_text("")

    def define(**modules):
        config = {"modules": {"maker": {"path": "maker", "record": "record.txt"}, **modules}}
        (tmp_path / "analyses.yml").write_text(yaml.safe_dump(config, sort_keys=False))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            _, targets = gm.workflow_from_yaml(tmp_path / "analyses.yml")
        return targets, [str(w.message) for w in caught if "waits" in str(w.message)]

    return define


def _write(path, text, mtime):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    os.utime(path, (mtime, mtime))


MADE = "steps/maker/table.txt"
USER = {"path": "user", "analyses": [{"name": "a", "table": MADE}]}


def test_table_is_waited_for_until_it_is_made(tables, tmp_path):
    targets, waits = tables(user=USER)
    assert targets["user"] == {} and "table" in targets["maker"]
    assert len(waits) == 1
    assert "user: analysis a waits" in waits[0]
    assert f"{MADE} does not exist yet: maker_table_all makes it" in waits[0]

    _write(tmp_path / "record.txt", "", 1000)
    _write(tmp_path / MADE, "x y", 1000)
    targets, waits = tables(user=USER)
    assert [t.name for t in targets["user"]["row"]] == ["user_row_a_x", "user_row_a_y"]
    assert not waits


def test_outdated_table_is_waited_for(tables, tmp_path):
    _write(tmp_path / MADE, "x", 1000)
    _write(tmp_path / "record.txt", "", 1001)
    targets, waits = tables(user=USER)
    assert targets["user"] == {} and "out of date" in waits[0]


def test_table_made_from_an_outdated_table_is_waited_for(tables, tmp_path):
    second = {"path": "maker", "record": MADE}
    user = {"path": "user", "analyses": [{"name": "a", "table": "steps/second/table.txt"}]}
    _write(tmp_path / MADE, "x", 1000)
    _write(tmp_path / "steps/second/table.txt", "x", 1002)
    _write(tmp_path / "record.txt", "", 1001)
    assert tables(second=second, user=user)[0]["user"] == {}
    _write(tmp_path / "record.txt", "", 999)
    assert "row" in tables(second=second, user=user)[0]["user"]


def test_table_that_nothing_makes_is_read_or_an_error(tables, tmp_path):
    user = {"path": "user", "analyses": [{"name": "a", "table": "mine.txt"}]}
    # a ValueError: the module raises the ConfigError of its own copy
    with pytest.raises(ValueError, match="user: analysis a: mine.txt does not exist"):
        tables(user=user)
    _write(tmp_path / "mine.txt", "x", 1000)
    targets, waits = tables(user=user)
    assert len(targets["user"]["row"]) == 1 and not waits


def test_references_to_waiting_targets_wait(tables, tmp_path):
    _write(tmp_path / "mine.txt", "x", 1000)
    user = {"path": "user", "analyses": [{"name": "a", "table": MADE},
                                         {"name": "b", "table": "mine.txt"}]}
    _write(tmp_path / "steps/user/b/x", "z", 1000)
    later = {"path": "user", "analyses": [
        {"name": "of_a", "table": "@user:row/a_x:out"},
        {"name": "of_b", "table": "@user:row/b_x:out"}]}
    every = {"path": "maker", "record": "@user:row:out"}  # of a and b: incomplete
    last = {"path": "user", "analyses": [{"name": "c", "table": "@later:row/of_a_z:out"}]}
    targets, waits = tables(user=user, later=later, every=every, last=last)
    assert [t.name for t in targets["later"]["row"]] == ["later_row_of_b_z"]
    assert targets["every"] == {} and targets["last"] == {}
    assert len(waits) == 4 and all("maker_table_all makes it" in w for w in waits)


def test_wrong_reference_is_an_error_when_nothing_waits(tables, tmp_path):
    _write(tmp_path / "mine.txt", "x", 1000)
    user = {"path": "user", "analyses": [{"name": "b", "table": "mine.txt"}]}
    later = {"path": "user", "analyses": [{"name": "c", "table": "@user:row/nope:out"}]}
    with pytest.raises(gm.ConfigError, match="no target user_row_nope"):
        tables(user=user, later=later)


# -- notebooks -----------------------------------------------------------

def _notebook(path, *sources, outputs=(), text="Title"):
    path.parent.mkdir(parents=True, exist_ok=True)
    cells = [{"cell_type": "markdown", "id": "t", "metadata": {}, "source": [text]}]
    cells += [{"cell_type": "code", "id": f"c{i}", "metadata": {}, "source": [s],
               "execution_count": None, "outputs": list(outputs)}
              for i, s in enumerate(sources)]
    path.write_text(json.dumps({"cells": cells, "metadata": {}, "nbformat": 4,
                                "nbformat_minor": 5}))


STREAM = {"output_type": "stream", "name": "stdout", "text": ["1"]}


def test_every_standard_notebook_must_be_named(tmp_path):
    module = tmp_path / "module"
    (module / "tools").mkdir(parents=True)
    (module / "tools/run_notebook.py").write_text("")
    for name in ("nb02_b", "nb01_a", "scratch"):
        _notebook(module / f"notebooks/{name}.ipynb", "1")
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        m = gm.Module(module, gwf, {"rate": 1}, {"type": "object"}, prefix="x",
                      output_dir="steps/x")
        with pytest.raises(gm.ConfigError, match="nb02_b"):
            m.notebooks({"name": "a"}, {"nb01_a.ipynb": {}})
        first, second = m.notebooks({"name": "a"}, {
            "nb02_b.ipynb": {}, "nb01_a.ipynb": {"t": ["one", "two"], "none": None}})
    assert first.name == "x_notebooks_a_nb01_a"
    assert first.inputs["files"] == ["one", "two"] and first.inputs["earlier"] == []
    assert second.inputs["earlier"] == [first.outputs["notebook"]]
    params = json.loads((tmp_path / "steps/x/notebooks/a/nb01_a.json").read_text())
    assert params["config"] == {"rate": 1, "name": "a"}


def test_notebook_names(tmp_path):
    for name in ("nb10_c", "nb02_b", "example"):
        _notebook(tmp_path / f"{name}.ipynb")
    assert gm.find_notebooks(tmp_path) == ["nb02_b.ipynb", "nb10_c.ipynb"]
    _notebook(tmp_path / "nb3_x.ipynb")
    with pytest.raises(gm.ConfigError, match="nb3_x"):
        gm.find_notebooks(tmp_path)


def test_notebook_hash_is_of_the_code(tmp_path):
    runner = _load(ROOT / "tools/run_notebook.py", "_test_runner")
    a, b = tmp_path / "a.ipynb", tmp_path / "b.ipynb"
    _notebook(a, "x = 'æ'")
    _notebook(b, "x = 'æ'", outputs=[STREAM], text="Other text")
    assert gm.notebook_hash(a) == gm.notebook_hash(b) == runner.code_hash(runner.read(a))
    _notebook(b, "x = 2")
    assert gm.notebook_hash(a) != gm.notebook_hash(b)


def _git(folder, *args):
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.com",
                    "-C", str(folder), *args], check=True, capture_output=True)


def test_new_outputs_of_a_notebook_are_not_changes(tmp_path):
    nb = tmp_path / "notebooks/nb01_a.ipynb"
    _notebook(nb, "print(1)")
    _git(tmp_path, "init", "-q")
    _git(tmp_path, "add", "-A")
    _git(tmp_path, "commit", "-qm", "x")
    _notebook(nb, "print(1)", outputs=[STREAM])
    assert not gm.git_state(tmp_path)["dirty"]
    _git(tmp_path, "add", "-A")
    assert not gm.git_state(tmp_path)["dirty"]
    _notebook(nb, "print(1)", outputs=[STREAM], text="Other text")
    assert gm.git_state(tmp_path)["dirty"]
    _notebook(nb, "print(2)")
    assert gm.git_state(tmp_path)["dirty"]


@pytest.fixture
def project(tmp_path):
    """Defines a project that uses this module and has its own notebooks."""
    (tmp_path / "tools").mkdir()
    (tmp_path / "tools/run_notebook.py").write_text("")

    def define(entries, names=("nb01_a", "nb02_b"), **section):
        for name in names:
            _notebook(tmp_path / f"notebooks/{name}.ipynb", "1")
        config = {"modules": {"mod": {"path": str(ROOT), **example_section(), **section}}}
        if entries is not None:
            config["notebooks"] = entries
        (tmp_path / "analyses.yml").write_text(yaml.safe_dump(config))
        with _nowarn():
            return gm.workflow_from_yaml(tmp_path / "analyses.yml")[0].targets

    return define


def test_project_notebooks_run_in_place_in_order(project, tmp_path):
    entries = {"nb02_b.ipynb": {"inputs": {"s": "@mod:notebooks:notebook"}},
               "nb01_a.ipynb": {"inputs": {}}}
    targets = project(entries)
    first, second = targets["notebooks_nb01_a"], targets["notebooks_nb02_b"]
    assert second.inputs["earlier"] == [first.outputs["done"]]
    standard = gm.find_notebooks(ROOT / "notebooks")
    assert len(second.inputs["files"]) == len(example_section()["analyses"]) * len(standard)
    assert "--in-place" in first.spec and str(tmp_path) not in first.spec
    # the notebook changes when it runs, so gwf must not follow the file
    assert not any(p.endswith("nb01_a.ipynb") for p in
                   first.flattened_inputs() + first.flattened_outputs())
    _notebook(tmp_path / "notebooks/nb01_a.ipynb", "1", outputs=[STREAM])
    assert project(entries, names=())["notebooks_nb01_a"].spec == first.spec
    _notebook(tmp_path / "notebooks/nb01_a.ipynb", "2")
    assert project(entries, names=())["notebooks_nb01_a"].spec != first.spec


def test_a_shared_sample_table_goes_to_all_notebooks(tmp_path):
    def define(**config):
        (tmp_path / "analyses.yml").write_text(yaml.safe_dump(
            {"modules": {"mod": {"path": str(ROOT), **example_section()}}, **config}))
        with _nowarn():
            return gm.workflow_from_yaml(tmp_path / "analyses.yml")[0].targets

    (tmp_path / "tools").mkdir()
    (tmp_path / "tools/run_notebook.py").write_text("")
    _notebook(tmp_path / "notebooks/nb01_a.ipynb", "1")
    entries = {"notebooks": {"nb01_a.ipynb": {}}}
    without = define(**entries)
    targets = define(**entries, sample_table={"path": "samples.tsv", "columns": {"sample": "ID"}})
    changed = {n for n in targets if targets[n].spec != without[n].spec}
    assert changed == {n for n in targets if "notebooks_" in n}  # the analyses do not rerun
    assert all("samples.tsv" in targets[n].inputs["files"] for n in changed)
    params = json.loads((tmp_path / "steps/notebooks/nb01_a.json").read_text())
    assert params["inputs"] == {"sample_table": "samples.tsv"}
    assert params["sample_columns"] == {"sample": "ID"}
    define(**entries, sample_table="samples.tsv")
    params = json.loads((tmp_path / "steps/notebooks/nb01_a.json").read_text())
    assert params["sample_columns"] == {}
    with pytest.raises(gm.ConfigError, match="sample_table"):
        define(**entries, sample_table={"columns": {}})


@pytest.mark.parametrize("entries, message", [
    (None, "nb01_a.ipynb, nb02_b.ipynb"),
    ({"nb01_a.ipynb": {}}, "nb02_b.ipynb read"),
    ({"nb01_a.ipynb": {}, "nb02_b.ipynb": {}, "nb03_c.ipynb": {}}, "nb03_c"),
    ({"nb01_a.ipynb": {"like": "mod/nope/nb01_x"}, "nb02_b.ipynb": {}}, "no such standard"),
])
def test_wrong_project_notebooks_are_errors(project, entries, message):
    with pytest.raises(gm.ConfigError, match=message):
        project(entries)


@pytest.mark.filterwarnings("ignore")
def test_project_notebooks_wait_with_their_inputs(tables, tmp_path):
    (tmp_path / "tools").mkdir()
    (tmp_path / "tools/run_notebook.py").write_text("")
    tables(user=USER)  # writes analyses.yml
    for name in ("nb01_a", "nb02_b", "nb03_c"):
        _notebook(tmp_path / f"notebooks/{name}.ipynb", "1")
    config = yaml.safe_load((tmp_path / "analyses.yml").read_text())
    config["notebooks"] = {"nb01_a.ipynb": {}, "nb03_c.ipynb": {},
                           "nb02_b.ipynb": {"inputs": {"rows": "@user:row:out"}}}
    (tmp_path / "analyses.yml").write_text(yaml.safe_dump(config, sort_keys=False))
    with pytest.warns(UserWarning, match="nb02_b .and the later ones. waits"):
        gwf, _ = gm.workflow_from_yaml(tmp_path / "analyses.yml")
    assert [n for n in gwf.targets if n.startswith("notebooks_")] == ["notebooks_nb01_a"]


# -- tools/gwf2dot.py ------------------------------------------------------

def _arrows(text):
    return {tuple(line.strip(" ;").replace('"', "").split(" -> "))
            for line in text.splitlines() if " -> " in line}


def _drawn(needs, modules, **kwargs):
    class Target:
        spec = ""

        def __init__(self, name):
            self.name = name
    modules = {m: {s: [Target(n) for n in names] for s, names in steps.items()}
               for m, steps in modules.items()}
    return _load(ROOT / "tools/gwf2dot.py", "_test_gwf2dot").dot(needs, modules, **kwargs)


def test_graph_of_steps():
    needs = {"a1": set(), "a2": set(), "b1": {"a1"}, "b2": {"a2"}, "c": {"a1", "b1", "b2"},
             "notebooks_nb01_x": {"c"}}
    modules = {"one": {"a": ["a1", "a2"], "b": ["b1", "b2"]}, "two": {"c": ["c"]}}
    text = _drawn(needs, modules)
    assert '"one/a" [label="a (2)"];' in text and '"two/c" [label="c"];' in text
    assert 'subgraph "cluster_one"' in text and 'subgraph "cluster_notebooks"' in text
    # a -> c is left out: a -> b -> c says the same
    assert _arrows(text) == {("one/a", "one/b"), ("one/b", "two/c"),
                             ("two/c", "notebooks/nb01_x")}
    each = _drawn(needs, modules, per_target=True)
    assert ("one/a1", "one/b1") in _arrows(each) and ("one/a1", "two/c") not in _arrows(each)


def test_graph_of_steps_that_take_turns():
    needs = {"in": set(), "x1": {"in"}, "y1": {"x1", "in"}, "x2": {"y1", "in"},
             "y2": {"x2", "in"}, "end": {"y2"}}
    text = _drawn(needs, {"m": {"in": ["in"], "x": ["x1", "x2"], "y": ["y1", "y2"],
                                "end": ["end"]}})
    assert "subgraph" not in text  # one module needs no frame
    assert _arrows(text) == {("m/in", "m/x"), ("m/x", "m/y"), ("m/y", "m/x"), ("m/y", "m/end")}


def test_graph_of_nothing_and_of_a_long_chain():
    assert "no analyses yet" in _drawn({}, {})
    chain = {str(i): {str(i - 1)} if i else set() for i in range(5000)}
    assert _arrows(_drawn(chain, {"m": {"s": list(chain)}})) == set()


def test_graph_figure_is_as_high_as_its_levels():
    draw = _load(ROOT / "tools/gwf2dot.py", "_test_gwf2dot")

    def height(needs):
        page = draw.figure(_drawn(needs, {"m": {n: [n] for n in needs}}))
        assert page.startswith("```{dot}\n") and page.endswith("}\n```\n")
        return float(page.split("fig-height: ")[1].split("\n")[0])
    chain = {"a": set(), "b": {"a"}, "c": {"b"}}
    assert height({}) == height({"a": set()}) == 0.5
    assert height(chain) == height({**chain, "d": {"a"}}) == 2.2
    rounds = {"x1": set(), "y1": {"x1"}, "x2": {"y1"}, "y2": {"x2"}}
    text = _drawn(rounds, {"m": {"x": ["x1", "x2"], "y": ["y1", "y2"]}})
    assert "fig-height: 1.35" in draw.figure(text)  # two levels, although in a circle
