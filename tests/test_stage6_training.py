"""Seal, channel ablation, training/selection isolation and real data contracts."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import torch

from perturbgraph.models.gnn import GraphSAGEConfig, PerturbationConditionedSignedGraphSAGE
from perturbgraph.models.gnn.checkpoint import load_checkpoint, save_checkpoint
from perturbgraph.models.layers import prepare_signed_graph
from perturbgraph.training.graph_data import (
    load_aligned_baselines, load_graph_development_data, validate_development_metadata,
)
from perturbgraph.training.graph_fit import fit_graphsage, graph_ablation, macro_mae, state_sha256
from perturbgraph.evaluation.metrics import evaluate

ROOT = Path(__file__).resolve().parents[1]


def toy():
    torch.manual_seed(8)
    x = torch.rand(5, 3)
    indices = torch.tensor([[0, 1, 1, 2], [1, 0, 2, 1]])
    graph = prepare_signed_graph(5, indices, torch.tensor([.4, .4, -.2, -.2]))
    tx, vx = torch.rand(3, 3), torch.rand(2, 3)
    ty = tx[:, :1] * .1 + x[:, 0][None, :] * .2
    vy = (vx[:, :1] * .1 + x[:, 0][None, :] * .2).numpy()
    config = GraphSAGEConfig(input_dim=3, hidden_dim=8, condition_dim=4, decoder_hidden_dim=8, dropout=.2)
    return x, graph, tx, ty, vx, vy, config


def test_sealed_target_canary_rejected_from_development_metadata():
    fixed = pd.DataFrame({"ensembl_id": ["a", "b", "sealed"], "split": ["train", "validation", "test"]})
    validate_development_metadata(["a", "b"], ["train", "validation"], fixed)
    with pytest.raises(ValueError, match="sealed"):
        validate_development_metadata(["a", "b", "sealed"], ["train", "validation", "test"], fixed)
    with pytest.raises(ValueError):
        validate_development_metadata(["a", "sealed"], ["train", "validation"], fixed)


def test_ablation_channels_counts_and_formal_graph_unchanged():
    _, graph, *_ = toy()
    original_positive, original_negative = graph.positive.values().clone(), graph.negative.values().clone()
    counts = {}
    for mode, positive, negative in [("full_signed", 2, 2), ("positive_only", 2, 0), ("no_graph", 0, 0)]:
        model = PerturbationConditionedSignedGraphSAGE()
        view = graph_ablation(model, graph, mode)
        assert (view.positive._nnz(), view.negative._nnz()) == (positive, negative)
        counts[mode] = model.parameter_count
        assert sum(p.numel() for p in model.parameters()) == 5665
    assert counts["full_signed"] > counts["positive_only"] > counts["no_graph"]
    torch.testing.assert_close(graph.positive.values(), original_positive, rtol=0, atol=0)
    torch.testing.assert_close(graph.negative.values(), original_negative, rtol=0, atol=0)


def test_validation_values_do_not_enter_training_gradients():
    x, graph, tx, ty, vx, vy, config = toy()
    first, _, a = fit_graphsage(x, graph, tx, ty, vx, vy, model_config=config, seed=17, max_epochs=1)
    second, _, b = fit_graphsage(x, graph, tx, ty, vx, vy + 100, model_config=config, seed=17, max_epochs=1)
    assert a["initial_state_sha256"] == b["initial_state_sha256"]
    assert a["history"][0]["train_MSE"] == b["history"][0]["train_MSE"]
    assert state_sha256(first) == state_sha256(second)
    assert a["best_validation_MAE"] != b["best_validation_MAE"]


def test_same_seed_reproducibility_and_minimum_mae_restoration():
    x, graph, tx, ty, vx, vy, config = toy()
    first, prediction, a = fit_graphsage(x, graph, tx, ty, vx, vy, model_config=config, seed=29, max_epochs=12, patience=3)
    second, repeated, b = fit_graphsage(x, graph, tx, ty, vx, vy, model_config=config, seed=29, max_epochs=12, patience=3)
    assert a["best_epoch"] == int(np.argmin([h["validation_MAE"] for h in a["history"]])) + 1
    assert a["history"] == b["history"] and state_sha256(first) == state_sha256(second)
    np.testing.assert_array_equal(prediction, repeated)
    _, metrics = evaluate(vy, prediction, ["v1", "v2"])
    assert metrics["MAE"] == macro_mae(vy, prediction) == a["best_validation_MAE"]


def test_patience_counter_and_checkpoint_restore(monkeypatch):
    import perturbgraph.training.graph_fit as module
    x, graph, tx, ty, vx, vy, config = toy()
    scores = iter([.5, .4, .6, .7, .4])
    monkeypatch.setattr(module, "macro_mae", lambda *_: next(scores))
    first, _, info = fit_graphsage(x, graph, tx, ty, vx, vy, model_config=config, seed=43, max_epochs=20, patience=2)
    assert info["best_epoch"] == 2 and info["epochs_run"] == 4 and info["early_stopped"]
    scores = iter([.5, .4, .4])
    second, _, _ = fit_graphsage(x, graph, tx, ty, vx, vy, model_config=config, seed=43, max_epochs=2, patience=2)
    assert state_sha256(first) == state_sha256(second)


@pytest.mark.parametrize("mode", ["full_signed", "no_graph", "positive_only"])
def test_trained_ablation_checkpoint_inference_roundtrip(mode, tmp_path):
    x, graph, tx, ty, vx, vy, config = toy()
    model, prediction, info = fit_graphsage(x, graph, tx, ty, vx, vy, model_config=config, seed=71, mode=mode, max_epochs=2)
    path = tmp_path / "trained.pt"
    provenance = {"mode": mode, "seed": 71}
    ids = [f"g{i}" for i in range(5)]
    save_checkpoint(path, model, ids, provenance, trained=True)
    loaded, metadata = load_checkpoint(path, expected_gene_ids=ids, expected_provenance=provenance)
    view = graph_ablation(loaded, graph, metadata["provenance"]["mode"])
    with torch.inference_mode():
        recovered = loaded(x, view, vx).numpy()
    np.testing.assert_array_equal(recovered, prediction)
    assert loaded.parameter_count == info["trainable_parameters"] and metadata["trained"]


def test_real_development_and_baselines_never_open_mixed_response_archive(monkeypatch):
    original = np.load
    def guarded(path, *args, **kwargs):
        assert Path(path).name not in {"target-responses.npz", "guide-gemgroup-responses.npz"}
        return original(path, *args, **kwargs)
    monkeypatch.setattr(np, "load", guarded)
    data = load_graph_development_data(ROOT)
    assert data.inputs.node_features.shape == (2000, 19)
    assert data.train_features.shape == (73, 19) and data.validation_features.shape == (16, 19)
    assert data.train_response.shape == (73, 2000) and data.validation_response.shape == (16, 2000)
    assert not (set(data.train_ids) & set(data.validation_ids))
    assert len(data.feature_names) == 19
    baselines = load_aligned_baselines(ROOT, data)
    assert set(baselines) == {"Zero-effect", "Mean-response", "Ridge", "MLP"}
