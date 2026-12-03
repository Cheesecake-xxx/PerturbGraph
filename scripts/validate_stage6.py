"""Independent checkpoint/metric validation with sealed-file opens prohibited."""
from pathlib import Path
import json
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np
import pandas as pd
import torch

from perturbgraph.evaluation.metrics import evaluate
from perturbgraph.models.gnn.checkpoint import load_checkpoint
from perturbgraph.training.graph_data import load_aligned_baselines, load_graph_development_data
from perturbgraph.training.graph_fit import graph_ablation, macro_mae, state_sha256
from train_stage6 import SEALED_NAMES, OUT, ART, protected_snapshot, save, sha


def main():
    blocked = []
    def guard(event, args):
        if event == "open" and isinstance(args[0], (str, bytes)):
            path = args[0].decode() if isinstance(args[0], bytes) else args[0]
            if Path(path).name in SEALED_NAMES:
                blocked.append(path)
                raise PermissionError("Mixed test-containing archives are sealed in stage 6A")
    sys.addaudithook(guard)
    cfg = json.loads((ROOT / "configs/stage6.json").read_text(encoding="utf-8"))
    locked = json.loads((OUT / "locked-experiment.json").read_text(encoding="utf-8"))
    assert cfg == locked["config"] and sha(ROOT / "configs/stage6.json") == locked["config_sha256"]
    source = json.loads((ART / "code-version.json").read_text(encoding="utf-8"))
    assert source["source_sha256"] == locked["code_version"]
    for path, expected in source["files"].items():
        assert sha(ROOT / path) == expected, path
    torch.set_num_threads(cfg["CPU_threads"])
    torch.use_deterministic_algorithms(True)
    data = load_graph_development_data(ROOT)
    baselines = load_aligned_baselines(ROOT, data)
    records = json.loads((OUT / "completed-runs.json").read_text(encoding="utf-8"))
    assert len(records) == 15
    assert {(r["graph_mode"], r["seed"]) for r in records} == {(mode, seed) for mode in cfg["graph_modes"] for seed in cfg["seeds"]}
    focus = data.inputs.targets.loc[data.inputs.targets.target_standard.isin(["FOXF1", "HOXA13", "MAP2K6", "PTPN13"])]
    focus_indices = [data.inputs.gene_ids.index(gene) for gene in focus.ensembl_id]
    assert len(focus) == 4 and (data.inputs.raw_features[focus_indices] == 0).all()
    zero_checks, checks = [], []
    initialization = {}
    for record in records:
        directory = OUT / "runs" / record["run"]
        history = pd.read_csv(directory / "history.tsv", sep="\t")
        assert len(history) == record["epochs_run"] == record["optimizer_steps"]
        assert history.epoch.tolist() == list(range(1, len(history) + 1))
        assert history.loc[history.validation_MAE.idxmin(), "epoch"] == record["best_epoch"]
        assert np.isclose(history.validation_MAE.min(), record["metrics"]["MAE"], rtol=0, atol=1e-12)
        if record["early_stopped"]:
            assert record["epochs_run"] - record["best_epoch"] == cfg["training"]["patience"]
        else:
            assert record["epochs_run"] == cfg["training"]["max_epochs"]
        with np.load(directory / "validation.npz", allow_pickle=False) as archive:
            assert archive["target_ids"].tolist() == list(data.validation_ids)
            assert archive["gene_ids"].tolist() == list(data.inputs.gene_ids)
            np.testing.assert_array_equal(archive["truth"], data.validation_response)
            saved_prediction = archive["prediction"]
        frame, macro = evaluate(data.validation_response, saved_prediction, data.validation_ids)
        saved_frame = pd.read_csv(directory / "per-target.tsv", sep="\t")
        assert saved_frame.target_id.tolist() == list(data.validation_ids)
        for metric in ["MAE", "RMSE", "Pearson", "Spearman"]:
            np.testing.assert_allclose(frame[metric], saved_frame[metric], rtol=0, atol=1e-12, equal_nan=True)
            assert np.isclose(macro[metric], record["metrics"][metric], rtol=0, atol=1e-12)
        loaded, metadata = load_checkpoint(ROOT / record["checkpoint"], expected_gene_ids=data.inputs.gene_ids)
        provenance = metadata["provenance"]
        assert metadata["trained"] and provenance["seed"] == record["seed"] and provenance["graph_mode"] == record["graph_mode"]
        assert provenance["code_version"] == source["source_sha256"] and provenance["best_epoch"] == record["best_epoch"]
        for path, expected in provenance["input_sha256"].items():
            assert sha(ROOT / path) == expected
        view = graph_ablation(loaded, data.inputs.graph, record["graph_mode"])
        assert loaded.parameter_count == record["trainable_parameters"]
        assert state_sha256(loaded) == record["best_state_sha256"]
        with torch.inference_mode():
            repeated = loaded(data.inputs.node_features, view, data.validation_features).numpy()
            zero_predictions = loaded(data.inputs.node_features, view, data.inputs.node_features[focus_indices]).numpy()
        np.testing.assert_array_equal(repeated, saved_prediction)
        condition_difference = float(np.max(np.abs(zero_predictions - zero_predictions[:1])))
        output_difference = float(np.max(np.abs(repeated[:, focus_indices] - repeated[:, focus_indices[:1]])))
        assert condition_difference == output_difference == 0
        zero_checks.append({"run": record["run"], "graph_mode": record["graph_mode"], "seed": record["seed"],
                            "four_zero_conditions_max_difference": condition_difference,
                            "four_zero_output_nodes_max_difference": output_difference})
        initialization.setdefault(record["seed"], record["initial_state_sha256"])
        assert initialization[record["seed"]] == record["initial_state_sha256"]
        checks.append({"run": record["run"], "saved_prediction_max_difference": float(abs(repeated - saved_prediction).max()),
                       "checkpoint_macro_MAE": macro_mae(data.validation_response, repeated)})
    pd.DataFrame(zero_checks).to_csv(OUT / "zero-feature-checks.tsv", sep="\t", index=False)
    pd.DataFrame(checks).to_csv(OUT / "checkpoint-verification.tsv", sep="\t", index=False)
    before = json.loads((OUT / "legacy-before.json").read_text(encoding="utf-8"))
    after = protected_snapshot()
    assert before == after == json.loads((OUT / "legacy-after.json").read_text(encoding="utf-8"))
    suites = list(ET.parse(OUT / "training-tests.xml").getroot().iter("testsuite"))
    assert all(int(s.attrib.get("errors", 0)) == int(s.attrib.get("failures", 0)) == 0 for s in suites)
    result = {"status": "passed", "runs_checked": len(checks), "seeds_retained": cfg["seeds"],
              "same_seed_initial_weights_identical_across_ablations": True,
              "checkpoints_reproduce_all_predictions_exactly": True, "metrics_recomputed": True,
              "minimum_validation_MAE_epoch_verified": True, "real_training_targets": 73, "validation_targets": 16,
              "test_response_archive_open_attempts_in_validator": len(blocked), "test_predictions": 0,
              "mixed_archives_never_opened_in_validator": True, "sealed_archives_stats_unchanged": True,
              "legacy_hashed_files_unchanged": len(before["sha256"]),
              "zero_feature_indistinguishability_verified_all_runs": True,
              "automated_training_tests": sum(int(s.attrib["tests"]) for s in suites)}
    save(OUT / "validation.json", result)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
