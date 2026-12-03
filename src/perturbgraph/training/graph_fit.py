"""Finite, CPU-only target-level training and message-channel ablations."""
import copy
import hashlib
import time

import numpy as np
import torch

from perturbgraph.models.gnn import GraphSAGEConfig, PerturbationConditionedSignedGraphSAGE
from perturbgraph.models.layers import SignedGraphChannels
from .fit import ResourceMonitor

GRAPH_MODES = ("full_signed", "no_graph", "positive_only")


def graph_ablation(model, graph, mode):
    """Runtime empty-channel views; the formal graph and stage-5 class stay intact.

    Freeze transformations with no active message input. All variants allocate
    the same model; effective trainable counts differ and must be reported.
    """
    if mode not in GRAPH_MODES:
        raise ValueError("Unknown graph ablation")
    for p in model.graph_layer.positive_transform.parameters():
        p.requires_grad_(mode != "no_graph")
    for p in model.graph_layer.negative_transform.parameters():
        p.requires_grad_(mode == "full_signed")
    empty = torch.sparse_coo_tensor(
        torch.empty((2, 0), dtype=torch.long), torch.empty(0, dtype=graph.positive.dtype),
        (graph.num_nodes, graph.num_nodes), device="cpu", check_invariants=True
    ).coalesce()
    if mode == "full_signed":
        return graph
    return SignedGraphChannels(empty if mode == "no_graph" else graph.positive, empty)


def state_sha256(model):
    digest = hashlib.sha256()
    for name, value in model.state_dict().items():
        digest.update(name.encode())
        digest.update(value.detach().cpu().contiguous().numpy().tobytes())
    return digest.hexdigest()


def macro_mae(truth, prediction):
    # Same float32 per-target reduction followed by float64 macro as evaluate().
    return float(np.asarray(np.abs(truth - prediction).mean(axis=1), dtype=np.float64).mean())


def fit_graphsage(node_features, graph, train_features, train_response,
                  validation_features, validation_response, *, model_config=None,
                  mode="full_signed", seed=17, CPU_threads=4, learning_rate=.001,
                  weight_decay=.01, max_epochs=300, patience=30, on_epoch=None):
    """MSE on training targets only; validation MAE chooses the restored state."""
    if node_features.device.type != "cpu" or train_response.device.type != "cpu":
        raise ValueError("CPU tensors required")
    expected = (train_features.shape[0], node_features.shape[0])
    if train_response.shape != expected or validation_response.shape != (validation_features.shape[0], node_features.shape[0]):
        raise ValueError("Target-level response dimensions differ")
    if any(not torch.isfinite(t).all() for t in [node_features, train_features, train_response, validation_features]) or not np.isfinite(validation_response).all():
        raise ValueError("Nonfinite training/validation input")
    if max_epochs < 1 or patience < 1:
        raise ValueError("Positive epoch and patience limits required")
    torch.set_num_threads(CPU_threads)
    torch.use_deterministic_algorithms(True)
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = PerturbationConditionedSignedGraphSAGE(model_config or GraphSAGEConfig()).cpu()
    initial_sha = state_sha256(model)
    view = graph_ablation(model, graph, mode)
    optimizer = torch.optim.AdamW([p for p in model.parameters() if p.requires_grad], lr=learning_rate, weight_decay=weight_decay)
    history, best_state = [], None
    best, best_epoch, waiting = float("inf"), 0, 0
    with ResourceMonitor() as resource:
        for epoch in range(1, max_epochs + 1):
            model.train()
            optimizer.zero_grad(set_to_none=True)
            prediction = model(node_features, view, train_features)
            loss = (prediction - train_response).square().mean(dim=1).mean()
            if not torch.isfinite(loss):
                raise ValueError("Nonfinite training loss")
            loss.backward()
            if any(p.grad is None or not torch.isfinite(p.grad).all() for p in model.parameters() if p.requires_grad):
                raise ValueError("Missing/nonfinite active parameter gradient")
            optimizer.step()
            model.eval()
            with torch.inference_mode():
                validation_prediction = model(node_features, view, validation_features).numpy()
            if not np.isfinite(validation_prediction).all():
                raise ValueError("Nonfinite validation prediction")
            score = macro_mae(validation_response, validation_prediction)
            improved = score < best
            if improved:
                best, best_epoch, waiting = score, epoch, 0
                best_state = copy.deepcopy(model.state_dict())
            else:
                waiting += 1
            row = {"epoch": epoch, "train_MSE": float(loss.detach()), "validation_MAE": score,
                   "checkpoint_improved": improved, "epochs_since_best": waiting}
            history.append(row)
            if on_epoch:
                on_epoch(row)
            if waiting >= patience:
                break
    model.load_state_dict(best_state)
    model.eval()
    start = time.perf_counter()
    with torch.inference_mode():
        final_prediction = model(node_features, view, validation_features).numpy().copy()
    inference_seconds = time.perf_counter() - start
    if not np.isclose(macro_mae(validation_response, final_prediction), best, rtol=0, atol=1e-12):
        raise ValueError("Restored checkpoint does not reproduce its selection MAE")
    return model, final_prediction, {
        "seed": seed, "graph_mode": mode, "best_epoch": best_epoch, "epochs_run": len(history),
        "early_stopped": len(history) < max_epochs, "epochs_since_best_at_stop": waiting,
        "best_validation_MAE": best, "history": history, "training_resource": resource.result,
        "inference_seconds_16_targets": inference_seconds,
        "allocated_parameters": sum(p.numel() for p in model.parameters()),
        "trainable_parameters": model.parameter_count, "initial_state_sha256": initial_sha,
        "best_state_sha256": state_sha256(model), "optimizer_steps": len(history),
    }
