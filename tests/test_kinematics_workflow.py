"""Contracts for the assocPV and uncertainty branches of the Make graph."""
import json
from pathlib import Path
import subprocess

import pytest
import yaml

from ntuple_analyzer import workflow
from ntuple_analyzer.adapters import kinematics, systematics
from ntuple_analyzer.cli import main
from ntuple_analyzer.config import SCHEMA, load_config, stage_config


def config(tmp_path, **kwargs):
    path = tmp_path / "analysis.yaml"
    path.write_text(yaml.safe_dump(dict(schema_version=SCHEMA, channel="JJP", run_dir="output") | kwargs))
    return load_config(path)


@pytest.mark.parametrize("channel", ["JJP", "JYP", "JJY"])
def test_mc_chain_and_stage_config(tmp_path, channel):
    cfg = config(tmp_path, channel=channel, dataset="mc", sample="DPS_1",
                 inputs={"raw_data": "raw.root"}, merge={"jobs": 1})
    graph = workflow.graph(cfg, "kinematics")
    assert list(graph) == ["merge", "splot", "kinematics"]
    assert graph["merge"]["inputs"] == [str(tmp_path / "raw.root")]
    assert "weighted_fit_result.root" in graph["splot"]["outputs"]
    changed = cfg | {"kinematics": {"weight_branch": "other"}}
    assert stage_config(cfg, "splot") == stage_config(changed, "splot")
    assert stage_config(cfg, "kinematics") != stage_config(changed, "kinematics")
    assert not Path(cfg["run_dir"]).exists()


def test_external_products_and_channel_limits(tmp_path):
    cfg = config(tmp_path, inputs={"selected_data": {"path": "selected.root"}})
    assert list(workflow.graph(cfg, "kinematics")) == ["splot", "kinematics"]
    assert list(workflow.graph(cfg | {"inputs": {"weighted_data": "w.root"}}, "kinematics")) == ["kinematics"]
    with pytest.raises(ValueError, match="require MC"):
        workflow.graph(cfg | {"channel": "JJY"}, "splot")
    with pytest.raises(ValueError, match="JJP only"):
        workflow.graph(cfg | {"channel": "JYP"}, "fit")
    with pytest.raises(ValueError, match="Unsupported"):
        workflow.graph(cfg | {"splot": {"output": "outside.root"}}, "splot")


def test_frozen_manifest_and_correction(tmp_path, monkeypatch):
    (tmp_path / "files.json").write_text('{"files":["input.root","root://example.invalid//x.root"]}')
    cfg = config(tmp_path, inputs={"merge_manifest": "files.json"},
                 splot={"correction": {"efficiency_map": "map.parquet"}})
    graph = workflow.graph(cfg, "splot")
    assert str(tmp_path / "input.root") in graph["merge"]["inputs"]
    assert graph["splot"]["inputs"] == [str(tmp_path / "map.parquet")]
    assert graph["splot"]["dependencies"] == ["merge"]
    makefile = workflow.prepare(cfg, "splot").read_text()
    assert "root://" not in makefile and "root:/" not in makefile
    calls = []
    monkeypatch.setattr(kinematics, "_run", lambda module, args: calls.append((module, args)))
    kinematics.execute("merge", cfg, tmp_path, tmp_path / "merged")
    assert json.loads((tmp_path / "merged/inputs.json").read_text()) == graph["merge"]["inputs"][1:]
    assert calls[0][0] == "scripts.kinematics.merge_apply_cuts"
    _, _, args, correction = kinematics._recipe("splot", cfg, tmp_path)
    assert args[args.index("--fit-weight-branch") + 1] == "effcorr_weight"
    assert "--efficiency-map" in correction


def test_group_plans_and_duplicate_run_dirs(tmp_path, capsys):
    for name in ("JJP", "JYP"):
        (tmp_path / f"{name}.yaml").write_text(yaml.safe_dump(dict(
            schema_version=SCHEMA, channel=name, run_dir=name, inputs={"raw_data": "file.root"})))
    path = tmp_path / "group.yaml"
    args = ["--config", str(path), "plan", "--target", "kinematics"]
    path.write_text(yaml.safe_dump(dict(schema_version=SCHEMA, analyses=["JJP.yaml", "JYP.yaml"])))
    assert main(args) == 0
    assert len(json.loads(capsys.readouterr().out)) == 2
    assert not (tmp_path / "JJP").exists()
    path.write_text(yaml.safe_dump(dict(schema_version=SCHEMA, analyses=["JJP.yaml"] * 2)))
    assert main(args) == 2
    assert "overlap" in capsys.readouterr().err


def test_fit_systematics_incomplete_results_never_publish(tmp_path, monkeypatch):
    path = Path("configs/systematics/fit_variations.yaml").resolve()
    cfg = config(tmp_path, inputs={"selected_data": "selected.root"},
                 systematics={"config": str(path), "sources": ["fit_background_model"]})
    (tmp_path / "selected.root").touch()
    assert list(workflow.graph(cfg, "systematics")) == ["systematics"]
    monkeypatch.setattr(systematics, "_run", lambda *args: None)
    with pytest.raises(RuntimeError, match="Missing variation"):
        workflow.execute_stage("systematics", cfg)
    assert workflow.status(cfg, ["systematics"]) == {"systematics": "failed"}
    with pytest.raises(ValueError, match="disabled"):
        workflow.graph(cfg | {"systematics": {"config": str(path), "sources": ["fit_range"]}}, "systematics")


def test_analytic_systematics_make_cache_and_provenance(tmp_path):
    variation = yaml.safe_load(Path("configs/systematics/mc_stat.yaml").read_text())
    variation["sources"][0]["enabled"] = True
    (tmp_path / "mc.yaml").write_text(yaml.safe_dump(variation))
    nominal = tmp_path / "nominal.json"
    nominal.write_text('{"nominal_corrected_yield": 80.0, "mc_stat_unc": 3.5}')
    cfg = config(tmp_path, inputs={"nominal_yield": "nominal.json"},
                 systematics={"config": "mc.yaml", "mc_stat_mode": "analytic"})
    assert workflow.run(cfg, "systematics") == 0
    stage = workflow.stage_dir(cfg, "systematics")
    result = json.loads((stage / "evaluated/efficiency_mc_stat.json").read_text())
    assert result["delta_sym"] == 3.5
    assert Path(result["variations"]["toys"]["manifest_path"]).is_file()
    stamp = (stage / ".complete.json").stat().st_mtime_ns
    assert workflow.run(cfg, "systematics") == 0
    assert (stage / ".complete.json").stat().st_mtime_ns == stamp
    nominal.write_text('{"nominal_corrected_yield": 81.0, "mc_stat_unc": 4.25}')
    assert workflow.status(cfg, ["systematics"]) == {"systematics": "stale"}


def test_condor_merge_and_launchers():
    for job in ("jjp_mc", "jyp_mc", "jjy_mc", "jjp_data", "jyp_data"):
        channel, dataset = job.split("_")
        text = Path(f"condor/{job}.sub").read_text()
        assert f'arguments = "merge --channel {channel.upper()} --dataset {dataset}' in text
        if dataset == "mc":
            assert "--sample $(MODE)" in text
    for script in Path("scripts/launchers").glob("*.sh"):
        subprocess.run(["bash", "-n", str(script)], check=True)
    subprocess.run(["bash", "-n", "condor/run_wrapper.sh"], check=True)


def test_fit_variations_follow_weighted_nominal(tmp_path):
    cfg = config(tmp_path, inputs={"selected_data": "selected.root"},
                 splot={"correction": {"efficiency_map": "map.parquet"}},
                 systematics={"config": str(Path("configs/systematics/fit_variations.yaml").resolve())})
    assert list(workflow.graph(cfg, "systematics")) == ["splot", "systematics"]
    *_, args = systematics._recipe(cfg, Path(cfg["run_dir"]))
    assert args[args.index("--fit-input") + 1].endswith("/stages/splot/corrected.root")
    assert args[args.index("--fit-weight-branch") + 1] == "effcorr_weight"


def test_derived_plot_manifests_are_separate(tmp_path, monkeypatch):
    from ntuple_analyzer.adapters import efficiency
    from efficiency_workflow import products

    source = tmp_path / "merged"
    source.mkdir()
    cfg = config(tmp_path, inputs={"efficiency_products": "merged"},
                 efficiency={"derived_plots": True})

    def derive(raw, target):
        path = target / "sample/derived/manifest.json"
        path.parent.mkdir(parents=True)
        path.write_text('{"counts": 3}')
        return {"sample": object()}

    def render(args):
        raw = Path(args[args.index("--derived-input-dir") + 1])
        target = Path(args[args.index("--output-dir") + 1])
        assert "--plots-only" in args and raw != target
        target.mkdir(parents=True)
        (target / "manifest.json").write_text(json.dumps({"source": str(raw)}))

    monkeypatch.setattr(products, "build_derived_efficiency_products", derive)
    monkeypatch.setattr(efficiency, "_run", render)
    workflow.execute_stage("acceptance", cfg)
    stage = workflow.stage_dir(cfg, "acceptance")
    assert json.loads((stage / "plots/manifest.json").read_text())["source"] == str(stage / "products")
    assert json.loads((stage / "products/sample/derived/manifest.json").read_text())["counts"] == 3
    assert not list(source.iterdir())
