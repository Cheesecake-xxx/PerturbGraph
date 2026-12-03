"""Fixed 3 x 5 CPU experiment; mixed response archives are never opened."""
from pathlib import Path
import csv
import hashlib
import json
import platform
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np
import pandas as pd
import torch

from perturbgraph.evaluation.metrics import evaluate
from perturbgraph.models.gnn import GraphSAGEConfig
from perturbgraph.models.gnn.checkpoint import save_checkpoint
from perturbgraph.training.graph_data import load_aligned_baselines, load_graph_development_data
from perturbgraph.training.graph_fit import fit_graphsage, graph_ablation

OUT = ROOT / "reports/stage6"
ART = ROOT / "artifacts/stage6"
INTERIM = ROOT / "data/interim/stage6"
SEALED_NAMES = {"target-responses.npz", "guide-gemgroup-responses.npz", "cells-panel.h5ad", "NormanWeissman2019_filtered.h5ad"}


def sha(path):
    if path.name in SEALED_NAMES:
        raise ValueError("Stage 6 does not open mixed response/expression archives even for hashing")
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def protected_snapshot():
    paths = {ROOT / "data/interim/stage3/development-data.npz"}
    expected = {}
    for stage in ["2", "3", "4", "4_5", "5"]:
        folder = ROOT / f"reports/stage{stage}"
        paths.update(p for p in folder.rglob("*") if p.is_file())
        expected.update(json.loads((folder / "artifact-sha256.json").read_text(encoding="utf-8")))
    paths.update(ROOT / p for p in expected)
    for folder in [ROOT / "data/processed/norman2019-v1", ROOT / "artifacts/stage3", ROOT / "artifacts/stage5"]:
        paths.update(p for p in folder.rglob("*") if p.is_file())
    paths.add(ROOT / "data/raw/NormanWeissman2019_filtered.h5ad")
    hashes, sealed = {}, {}
    for path in sorted(paths):
        relative = path.relative_to(ROOT).as_posix()
        if path.name in SEALED_NAMES:
            stat = path.stat()
            sealed[relative] = {"bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns, "content_opened": False}
        else:
            digest = sha(path)
            if relative in expected and digest != expected[relative]:
                raise ValueError(f"Protected artifact differs from prior manifest: {relative}")
            hashes[relative] = digest
    return {"sha256": hashes, "unopened_sealed_archives_stat_only": sealed}


def code_version():
    paths = list((ROOT / "src/perturbgraph").rglob("*.py"))
    paths += [ROOT / "scripts/train_stage6.py", ROOT / "configs/stage6.json", ROOT / "tests/test_stage6_training.py"]
    hashes = {p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(paths)}
    aggregate = hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
    return {"kind": "content-addressed source snapshot", "source_sha256": aggregate,
            "files": hashes, "git_commit": None, "git_note": "Repository HEAD is unborn; use the recorded source hashes, not a fabricated commit"}


def train():
    for folder in [OUT, ART, INTERIM]:
        folder.mkdir(parents=True, exist_ok=True)
    cfg = json.loads((ROOT / "configs/stage6.json").read_text(encoding="utf-8"))
    assert cfg["seeds"] == [17, 29, 43, 71, 101] and cfg["sensitivity_experiments"] == []
    assert cfg["training"]["loss"] == "MSE" and cfg["training"]["minimum_improvement"] == 0
    assert cfg["model"] == json.loads((ROOT / "configs/stage5.json").read_text(encoding="utf-8"))["model"]
    assert torch.version.cuda is None
    if (OUT / "completed-runs.json").exists():
        raise FileExistsError("Completed stage-6 runs already exist; review them rather than silently retraining")
    before = protected_snapshot()
    save(OUT / "legacy-before.json", before)
    source = code_version()
    save(ART / "code-version.json", source)
    save(ART / "experiment-config.json", cfg)
    save(OUT / "locked-experiment.json", {"config": cfg, "config_sha256": sha(ROOT / "configs/stage6.json"), "code_version": source["source_sha256"]})
    data = load_graph_development_data(ROOT)
    baselines = load_aligned_baselines(ROOT, data)
    input_hashes = {path: sha(ROOT / path) for path in [
        cfg["development_response_source"], cfg["graph"], "artifacts/stage3/all-panel-gene-control-features.npz",
        "artifacts/stage3/feature-scaler.joblib", "data/processed/norman2019-v1/gene-panel.tsv",
        "data/processed/norman2019-v1/target-splits.tsv"]}
    save(ART / "feature-order.json", {"feature_names": list(data.feature_names), "gene_ids": list(data.inputs.gene_ids),
                                       "train_target_ids": list(data.train_ids), "validation_target_ids": list(data.validation_ids)})
    for split, ids, features, response in [
        ("train", data.train_ids, data.train_features, data.train_response.numpy()),
        ("validation", data.validation_ids, data.validation_features, data.validation_response),
    ]:
        np.savez_compressed(INTERIM / f"{split}.npz", features=features.numpy(), response=response,
                            target_ids=np.array(ids), gene_ids=np.array(data.inputs.gene_ids), feature_names=np.array(data.feature_names))
    y = data.train_response.numpy()
    distribution = {"n_targets": len(y), "n_genes": y.shape[1], "minimum": float(y.min()), "maximum": float(y.max()),
                    "absolute_quantiles": {str(q): float(np.quantile(abs(y), q)) for q in [.5, .9, .95, .99, .999, 1.]},
                    "n_abs_gt_0_5": int((abs(y) > .5).sum()), "n_abs_gt_1": int((abs(y) > 1).sum()),
                    "loss_policy": "Predeclared MSE only; no clipping, response normalization, Huber selection or expanded search"}
    save(OUT / "training-response-distribution.json", distribution)
    shapes = {"nodes": list(data.inputs.node_features.shape), "train_features": list(data.train_features.shape),
              "validation_features": list(data.validation_features.shape), "train_response": list(y.shape),
              "validation_response": list(data.validation_response.shape)}
    save(OUT / "data-interface-audit.json", {"shapes": shapes, "gene_ids": list(data.inputs.gene_ids),
         "feature_names": list(data.feature_names), "train_ids": list(data.train_ids), "validation_ids": list(data.validation_ids),
         "input_sha256": input_hashes, "n_positive_directed": data.inputs.graph.positive._nnz(),
         "n_negative_directed": data.inputs.graph.negative._nnz(), "fixed_split": {"train": 73, "validation": 16, "test": 15},
         "node_and_target_feature_definition_identical": True, "response_order_matches_panel": True,
         "baseline_truth_exact_match_all_four": True, "source": "Audited stage-3 89-target cache of unchanged stage-2 labels; no label recomputation",
         "mixed_response_archives_opened": False, "test_predictions": 0})
    baseline_frames, baseline_metrics = [], []
    prior_metrics = pd.read_csv(ROOT / "reports/stage3/validation-comparison.tsv", sep="\t").set_index("model")
    for name, prediction in baselines.items():
        frame, macro = evaluate(data.validation_response, prediction, data.validation_ids)
        for metric in ["MAE", "RMSE", "Pearson", "Spearman"]:
            assert pd.isna(prior_metrics.loc[name, metric]) if macro[metric] is None else np.isclose(macro[metric], prior_metrics.loc[name, metric], rtol=0, atol=1e-12)
        frame.insert(0, "model", name)
        baseline_frames.append(frame)
        baseline_metrics.append({"model": name, **macro})
    pd.concat(baseline_frames).to_csv(OUT / "baseline-per-target.tsv", sep="\t", index=False)
    pd.DataFrame(baseline_metrics).to_csv(OUT / "baseline-macro.tsv", sep="\t", index=False)
    print(json.dumps({"preflight": "passed", "shapes": shapes, "training_response": distribution}, ensure_ascii=False), flush=True)
    records, initial_hashes = [], {}
    for mode in cfg["graph_modes"]:
        for seed in cfg["seeds"]:
            name = f"{mode}-seed{seed}"
            directory = OUT / "runs" / name
            directory.mkdir(parents=True, exist_ok=True)
            if (directory / "run.json").exists():
                raise FileExistsError(f"Existing run is retained: {name}")
            save(directory / "status.json", {"status": "running", "seed": seed, "mode": mode})
            with (directory / "history.tsv").open("w", encoding="utf-8", newline="", buffering=1) as handle:
                writer = csv.DictWriter(handle, fieldnames=["epoch", "train_MSE", "validation_MAE", "checkpoint_improved", "epochs_since_best"], delimiter="\t")
                writer.writeheader()
                model, prediction, info = fit_graphsage(
                    data.inputs.node_features, data.inputs.graph, data.train_features, data.train_response,
                    data.validation_features, data.validation_response, model_config=GraphSAGEConfig(**cfg["model"]),
                    mode=mode, seed=seed, CPU_threads=cfg["CPU_threads"],
                    learning_rate=cfg["training"]["learning_rate"], weight_decay=cfg["training"]["weight_decay"],
                    max_epochs=cfg["training"]["max_epochs"], patience=cfg["training"]["patience"], on_epoch=writer.writerow,
                )
            initial_hashes.setdefault(seed, info["initial_state_sha256"])
            assert initial_hashes[seed] == info["initial_state_sha256"]
            frame, macro = evaluate(data.validation_response, prediction, data.validation_ids)
            frame.to_csv(directory / "per-target.tsv", sep="\t", index=False)
            np.savez_compressed(directory / "validation.npz", truth=data.validation_response, prediction=prediction,
                                target_ids=np.array(data.validation_ids), gene_ids=np.array(data.inputs.gene_ids))
            info.pop("history")
            provenance = {"code_version": source["source_sha256"], "data_version": "norman2019-v1",
                          "input_sha256": input_hashes, "graph_mode": mode, "seed": seed,
                          "model_graph_version": "stage4 Pearson K12 union stable, signed",
                          "training": cfg["training"], "feature_names": list(data.feature_names), "best_epoch": info["best_epoch"]}
            save_checkpoint(ART / f"{name}.pt", model, data.inputs.gene_ids, provenance, trained=True)
            record = {"run": name, **info, "metrics": macro, "checkpoint": f"artifacts/stage6/{name}.pt"}
            save(directory / "run.json", record)
            save(directory / "status.json", {"status": "complete"})
            records.append(record)
            save(OUT / "running-results.json", records)
            print(json.dumps({"completed_run": name, "epochs": info["epochs_run"], "best_epoch": info["best_epoch"],
                              "MAE": macro["MAE"], "RMSE": macro["RMSE"], "seconds": info["training_resource"]["elapsed_seconds"]}, ensure_ascii=False), flush=True)
    after = protected_snapshot()
    assert before == after
    save(OUT / "legacy-after.json", after)
    save(OUT / "completed-runs.json", records)
    save(OUT / "data-access-audit.json", {"development_response_cache": cfg["development_response_source"],
         "training_response_rows_used_for_gradients": list(data.train_ids), "validation_rows_used_for_early_stopping": list(data.validation_ids),
         "test_response_archive_open_calls": 0, "test_response_rows_decoded": 0, "test_predictions": 0,
         "baseline_retrained": False, "paired_initialization_across_modes": True,
         "protected_hashed_files_unchanged": len(before["sha256"]),
         "sealed_archives_stat_only_unchanged": list(before["unopened_sealed_archives_stat_only"]),
         "CPU_only": True, "CPU_threads": cfg["CPU_threads"], "python": platform.python_version(), "torch": str(torch.__version__)})
    print("All 15 fixed runs completed; test archives remain unopened.", flush=True)


if __name__ == "__main__":
    try:
        train()
    except Exception as error:
        OUT.mkdir(parents=True, exist_ok=True)
        save(OUT / "failure.json", {"status": "failed", "error_type": type(error).__name__, "message": str(error)})
        raise
