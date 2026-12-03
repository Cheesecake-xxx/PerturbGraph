"""Stage 6A target-level data, using the already sealed 89-target cache only."""
from dataclasses import dataclass
import json
from pathlib import Path

import joblib
import numpy as np
import torch

from .gnn_inputs import GraphSAGEInputs, load_graphsage_inputs, validate_gene_order


@dataclass(frozen=True)
class GraphDevelopmentData:
    inputs: GraphSAGEInputs
    train_ids: tuple[str, ...]
    validation_ids: tuple[str, ...]
    train_features: torch.Tensor
    validation_features: torch.Tensor
    train_response: torch.Tensor
    validation_response: np.ndarray
    feature_names: tuple[str, ...]


def validate_development_metadata(ids, splits, fixed_targets):
    """Validate identities *before* decoding any cached response values."""
    ids, splits = np.asarray(ids), np.asarray(splits)
    if ids.ndim != 1 or splits.shape != ids.shape or len(set(ids.tolist())) != len(ids):
        raise ValueError("Duplicate or malformed development target metadata")
    fixed = fixed_targets.set_index("ensembl_id").split.to_dict()
    allowed = {gene for gene, split in fixed.items() if split in ("train", "validation")}
    if set(ids.tolist()) != allowed or any(fixed.get(gene) != split for gene, split in zip(ids, splits)):
        raise ValueError("Development cache contains sealed/missing targets or incorrect splits")


def load_graph_development_data(root: str | Path) -> GraphDevelopmentData:
    """No fallback to the mixed train/validation/test response archive.

    The cache was produced and validated in stage 3 directly from stage 2
    labels. Only after checking that its metadata is exactly train+validation
    do we decode its 89 response rows. Labels are never recomputed.
    """
    root = Path(root)
    inputs = load_graphsage_inputs(root)
    path = root / "data/interim/stage3/development-data.npz"
    if not path.is_file():
        raise FileNotFoundError("The sealed stage-3 development cache is required; no mixed-archive fallback")
    with np.load(path, allow_pickle=False) as archive:
        ids, splits = archive["target_ids"], archive["splits"]
        validate_development_metadata(ids, splits, inputs.targets)
        validate_gene_order(inputs.gene_ids, archive["gene_ids"].tolist())
        names = tuple(archive["feature_names"].tolist())
        if names != inputs.feature_names:
            raise ValueError("Target and node feature column order differs")
        positions = np.array([inputs.gene_ids.index(gene) for gene in ids])
        np.testing.assert_array_equal(archive["raw_features"], inputs.raw_features[positions])
        np.testing.assert_array_equal(archive["features"].astype(np.float32), inputs.node_features[positions].numpy())
        response = archive["responses"]
    if response.shape != (89, 2000) or not np.isfinite(response).all():
        raise ValueError("Expected finite cached development responses [89,2000]")
    train, validation = splits == "train", splits == "validation"
    if (int(train.sum()), int(validation.sum())) != (73, 16):
        raise ValueError("Fixed 73/16 development split changed")
    # Confirm the cached training mean against the existing fitted baseline.
    baseline = joblib.load(root / "artifacts/stage3/mean-response.joblib")
    np.testing.assert_allclose(response[train].mean(axis=0, dtype=np.float64), baseline.mean, rtol=0, atol=1e-12)
    access = json.loads((root / "reports/stage3/data-access-audit.json").read_text(encoding="utf-8"))
    if set(ids[train]) != set(access["train_ids"]) or set(ids[validation]) != set(access["validation_ids"]):
        raise ValueError("Development IDs disagree with the audited baseline inputs")
    return GraphDevelopmentData(
        inputs, tuple(ids[train].tolist()), tuple(ids[validation].tolist()),
        inputs.node_features[positions[train]], inputs.node_features[positions[validation]],
        torch.from_numpy(response[train].astype(np.float32)), response[validation].copy(), names,
    )


def load_aligned_baselines(root: str | Path, data: GraphDevelopmentData) -> dict:
    """Read existing validation predictions; verify every truth row and gene ID."""
    root = Path(root)
    results = {}
    for name in ["Zero-effect", "Mean-response", "Ridge", "MLP"]:
        path = root / f"reports/stage3/validation/{name.lower()}.npz"
        with np.load(path, allow_pickle=False) as archive:
            validate_gene_order(data.inputs.gene_ids, archive["gene_ids"].tolist())
            ids = archive["target_ids"].tolist()
            if len(set(ids)) != 16 or set(ids) != set(data.validation_ids):
                raise ValueError("Baseline validation targets differ")
            order = [ids.index(gene) for gene in data.validation_ids]
            truth, prediction = archive["truth"][order], archive["prediction"][order]
        np.testing.assert_array_equal(truth, data.validation_response)
        if prediction.shape != truth.shape or not np.isfinite(prediction).all():
            raise ValueError("Invalid baseline predictions")
        results[name] = prediction
    return results
