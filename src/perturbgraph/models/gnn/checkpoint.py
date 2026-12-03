"""CPU checkpoints with explicit data-order/provenance binding."""
from pathlib import Path

import torch

from .perturbation_conditioned_graphsage import GraphSAGEConfig, PerturbationConditionedSignedGraphSAGE


def save_checkpoint(path, model, gene_ids, provenance, *, trained=False):
    """Store shared weights plus metadata; the graph/features remain external.

    Stage 5 passes trained=False and saves only fresh initialization. Synthetic
    training in tests is not exported as a biological response model.
    """
    gene_ids = list(gene_ids)
    if len(gene_ids) != len(set(gene_ids)):
        raise ValueError("Checkpoint gene IDs must be unique")
    payload = {
        "format_version": 1, "model_type": "perturbation_conditioned_signed_graphsage",
        "config": model.configuration(),
        "state_dict": {name: tensor.detach().cpu().clone() for name, tensor in model.state_dict().items()},
        "gene_ids": gene_ids, "provenance": provenance, "trained": bool(trained),
        "expression_scale": "condition-mean log1p(10000*UMI/full-library) difference",
    }
    torch.save(payload, Path(path))


def load_checkpoint(path, *, expected_gene_ids=None, expected_provenance=None):
    payload = torch.load(Path(path), map_location="cpu", weights_only=True)
    if payload["format_version"] != 1 or payload["model_type"] != "perturbation_conditioned_signed_graphsage":
        raise ValueError("Unsupported checkpoint format")
    if expected_gene_ids is not None and payload["gene_ids"] != list(expected_gene_ids):
        raise ValueError("Checkpoint gene order differs from requested panel")
    if expected_provenance is not None and payload["provenance"] != expected_provenance:
        raise ValueError("Checkpoint graph/feature provenance mismatch")
    model = PerturbationConditionedSignedGraphSAGE(GraphSAGEConfig(**payload["config"]))
    model.load_state_dict(payload["state_dict"], strict=True)
    model.eval()
    return model, {key: value for key, value in payload.items() if key != "state_dict"}
