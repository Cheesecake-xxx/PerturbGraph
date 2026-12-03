"""Shared read-only model and provenance helpers for the final test."""
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import joblib
import numpy as np
import torch

from perturbgraph.evaluation.holdout import file_sha256, write_json
from perturbgraph.models.baselines.mlp import MLPResponse
from perturbgraph.models.gnn.checkpoint import load_checkpoint
from perturbgraph.training.graph_fit import graph_ablation

OUT = ROOT / "reports/stage6B"
SEALED = {"target-responses.npz", "guide-gemgroup-responses.npz", "cells-panel.h5ad", "NormanWeissman2019_filtered.h5ad"}
DISPLAY = {"full_signed": "Full Signed GraphSAGE", "no_graph": "No-Graph", "positive_only": "Positive-only GraphSAGE"}
PROTOCOL_FILES = ["configs/stage6B.json", "src/perturbgraph/evaluation/holdout.py", "tests/test_final_holdout.py",
                  "scripts/stage6B_common.py", "scripts/freeze_stage6B.py", "scripts/evaluate_stage6B.py",
                  "scripts/report_stage6B.py", "scripts/verify_stage6B.py"]


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def protected_snapshot():
    expected, paths = {}, set()
    for stage in ["2", "3", "4", "4_5", "5", "6"]:
        folder = ROOT / f"reports/stage{stage}"
        expected.update(read_json(folder / "artifact-sha256.json"))
        paths.update(p for p in folder.rglob("*") if p.is_file())
    paths.update(ROOT / relative for relative in expected)
    for folder in [ROOT / "data/processed/norman2019-v1", ROOT / "artifacts/stage3", ROOT / "artifacts/stage5", ROOT / "artifacts/stage6"]:
        paths.update(p for p in folder.rglob("*") if p.is_file())
    paths.add(ROOT / "data/raw/NormanWeissman2019_filtered.h5ad")
    hashes, sealed_stats = {}, {}
    for path in sorted(paths):
        relative = path.relative_to(ROOT).as_posix()
        if path.name in SEALED:
            stat = path.stat()
            sealed_stats[relative] = {"bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns, "content_opened": False}
        else:
            digest = file_sha256(path)
            if relative in expected and digest != expected[relative]:
                raise ValueError(f"Prior artifact hash mismatch: {relative}")
            hashes[relative] = digest
    prior_stats = read_json(ROOT / "reports/stage6/legacy-after.json")["unopened_sealed_archives_stat_only"]
    if sealed_stats != prior_stats:
        raise ValueError("A sealed archive's size or mtime differs from stage 6A")
    return {"sha256": hashes, "sealed_archive_stats": sealed_stats}


def model_registry(config):
    card = read_json(ROOT / "artifacts/stage3/model-card.json")
    rows = []
    for name in config["baselines"]:
        slug = name.lower()
        rows.append({"run": slug, "model": name, "family": "baseline", "seed": card["config"]["seed"],
                     "graph_mode": "baseline", "checkpoint": f"artifacts/stage3/{slug}.{'pt' if name == 'MLP' else 'joblib'}",
                     "validation_predictions": f"reports/stage3/validation/{slug}.npz"})
    records = read_json(ROOT / "reports/stage6/completed-runs.json")
    lookup = {(r["graph_mode"], r["seed"]): r for r in records}
    if len(records) != 15 or len(lookup) != 15:
        raise ValueError("Expected all fifteen stage-6A checkpoints")
    for mode in config["graph_modes"]:
        for seed in config["seeds"]:
            record = lookup[(mode, seed)]
            rows.append({"run": record["run"], "model": DISPLAY[mode], "family": "gnn", "seed": seed,
                         "graph_mode": mode, "checkpoint": record["checkpoint"], "best_epoch": record["best_epoch"],
                         "validation_predictions": f"reports/stage6/runs/{record['run']}/validation.npz",
                         "training_record": f"reports/stage6/runs/{record['run']}/run.json"})
    return rows


def load_model(entry, inputs):
    if entry["family"] == "gnn":
        model, metadata = load_checkpoint(ROOT / entry["checkpoint"], expected_gene_ids=inputs.gene_ids)
        view = graph_ablation(model, inputs.graph, entry["graph_mode"])
        return model, view, metadata
    if entry["model"] == "MLP":
        payload = torch.load(ROOT / entry["checkpoint"], map_location="cpu", weights_only=True)
        if payload["gene_ids"] != list(inputs.gene_ids):
            raise ValueError("Baseline MLP gene order mismatch")
        hp = payload["hyperparameters"]
        model = MLPResponse(payload["input_dim"], payload["output_dim"], hp["hidden"], hp["dropout"])
        model.load_state_dict(payload["state_dict"], strict=True)
        model.eval()
        return model, None, {"hyperparameters": hp}
    return joblib.load(ROOT / entry["checkpoint"]), None, {}


def predict(model, view, entry, inputs, target_ids, scaler):
    positions = [inputs.gene_ids.index(gene) for gene in target_ids]
    if entry["family"] == "gnn":
        model.eval()
        with torch.inference_mode():
            result = model(inputs.node_features, view, inputs.node_features[positions]).numpy().copy()
    else:
        # Preserve stage 3's float64 scaler path, including Ridge's original dtype.
        features = scaler.transform(inputs.raw_features[positions])
        np.testing.assert_array_equal(features.astype(np.float32), inputs.node_features[positions].numpy())
        result = model.predict(features)
    if result.shape != (len(target_ids), 2000) or not np.isfinite(result).all():
        raise ValueError("Invalid frozen-model prediction")
    return result


def model_names(config):
    return config["baselines"] + [DISPLAY[mode] for mode in config["graph_modes"]]


def freeze_report_paths():
    return OUT / "freeze.json", OUT / "freeze.json.sha256"
