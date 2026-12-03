"""Read-only graph/feature inputs for GNN; deliberately no response loader."""
from dataclasses import dataclass
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy import sparse
import torch

from perturbgraph.models.layers import SignedGraphChannels, prepare_signed_graph


@dataclass(frozen=True)
class GraphSAGEInputs:
    gene_ids: tuple[str, ...]
    feature_names: tuple[str, ...]
    raw_features: np.ndarray
    node_features: torch.Tensor
    graph: SignedGraphChannels
    targets: pd.DataFrame

    def target_features(self, gene_id: str) -> torch.Tensor:
        """ID only selects a frozen control feature row; it is not a model input."""
        try:
            index = self.gene_ids.index(gene_id)
        except ValueError as exc:
            raise ValueError("Target is outside the fixed gene panel") from exc
        return self.node_features[index:index + 1]


def validate_gene_order(*orders) -> None:
    expected = list(orders[0])
    if len(expected) != len(set(expected)):
        raise ValueError("Gene IDs must be unique")
    if any(list(order) != expected for order in orders[1:]):
        raise ValueError("Gene order mismatch between panel, features or graph")


def load_graphsage_inputs(root: str | Path) -> GraphSAGEInputs:
    """Reuse exactly stage 3's descriptors and training-only fitted scaler.

    Only the control-feature archive, scaler, gene/node/target metadata and
    signed graph are parsed. No cell expression or response archive is opened.
    """
    root = Path(root)
    data = root / "data/processed/norman2019-v1"
    panel = pd.read_csv(data / "gene-panel.tsv", sep="\t")
    nodes = pd.read_csv(data / "graphs/gene_nodes.tsv", sep="\t")
    targets = pd.read_csv(data / "target-splits.tsv", sep="\t")
    feature_report = json.loads((root / "reports/stage3/features.json").read_text(encoding="utf-8"))
    access = json.loads((root / "reports/stage3/data-access-audit.json").read_text(encoding="utf-8"))
    graph_metadata = json.loads((data / "graphs/graph_metadata.json").read_text(encoding="utf-8"))
    if graph_metadata["main_graph"]["candidate"] != "pearson-k12-union":
        raise ValueError("Expected the frozen Pearson K12 union main graph")
    with np.load(root / "artifacts/stage3/all-panel-gene-control-features.npz", allow_pickle=False) as archive:
        raw = archive["features"].copy()
        gene_ids = archive["gene_ids"].tolist()
        names = archive["feature_names"].tolist()
    validate_gene_order(panel.gene_id, nodes.gene_id, gene_ids)
    if raw.shape != (2000, 19) or names != feature_report["names"] or not np.isfinite(raw).all():
        raise ValueError("Invalid frozen control feature contract")
    if not nodes.node_index.eq(np.arange(2000)).all():
        raise ValueError("Graph node_index must match the panel row order")
    if targets.groupby("split").size().to_dict() != {"train": 73, "validation": 16, "test": 15} or not targets.ensembl_id.is_unique:
        raise ValueError("Fixed target split contract changed")
    train_ids = set(targets.loc[targets.split.eq("train"), "ensembl_id"])
    if set(access["scaler_fit_ids"]) != train_ids or len(access["scaler_fit_ids"]) != 73:
        raise ValueError("Scaler provenance does not match 73 training targets")
    scaler = joblib.load(root / "artifacts/stage3/feature-scaler.joblib")
    positions = {gene: i for i, gene in enumerate(gene_ids)}
    training = raw[[positions[gene] for gene in access["scaler_fit_ids"]]]
    # Verify frozen statistics without fitting or updating the scaler.
    if int(scaler.n_samples_seen_) != 73 or scaler.n_features_in_ != 19:
        raise ValueError("Unexpected scaler fit dimensions")
    if not np.allclose(scaler.mean_, training.mean(axis=0), rtol=1e-10, atol=1e-12) or not np.allclose(scaler.var_, training.var(axis=0), rtol=1e-10, atol=1e-12):
        raise ValueError("Scaler statistics do not reproduce training-target features")
    transformed = scaler.transform(raw).astype(np.float32)
    if not np.isfinite(transformed).all():
        raise ValueError("Nonfinite standardized features")
    a = sparse.load_npz(data / "graphs/graph_pearson.npz").tocsr()
    a.check_format(full_check=True)
    if a.shape != (2000, 2000) or not np.isfinite(a.data).all() or np.any(a.diagonal() != 0) or (a - a.T).nnz:
        raise ValueError("Formal graph is not finite, symmetric, loopless 2000x2000")
    if not np.array_equal(np.diff(a.indptr), nodes.pearson_degree):
        raise ValueError("Formal graph and node degrees disagree")
    coo = a.tocoo(copy=False)
    edge_index = torch.from_numpy(np.stack([coo.row, coo.col]).astype(np.int64))
    graph = prepare_signed_graph(2000, edge_index, torch.from_numpy(coo.data.astype(np.float32)))
    return GraphSAGEInputs(tuple(gene_ids), tuple(names), raw, torch.from_numpy(transformed), graph, targets)
