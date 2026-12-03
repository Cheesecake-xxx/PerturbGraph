"""Shared node context + global target features -> conditional response vector."""
from dataclasses import asdict, dataclass

import torch
from torch import nn

from perturbgraph.models.layers import SignedGraphChannels, SignedSAGEConv


@dataclass(frozen=True)
class GraphSAGEConfig:
    input_dim: int = 19
    hidden_dim: int = 32
    condition_dim: int = 16
    decoder_hidden_dim: int = 32
    num_layers: int = 1
    dropout: float = 0.2

    def __post_init__(self):
        for dimension in [self.input_dim, self.hidden_dim, self.condition_dim, self.decoder_hidden_dim]:
            if not isinstance(dimension, int) or dimension < 1:
                raise ValueError("Feature dimensions must be positive integers")
        if self.num_layers != 1:
            raise ValueError("Stage 5 implements the specified single message-passing layer")
        if not 0 <= self.dropout < 1:
            raise ValueError("Dropout must be in [0, 1)")


class PerturbationConditionedSignedGraphSAGE(nn.Module):
    """CPU model without target-ID parameters or node-specific embeddings.

    GraphSAGE encodes static control-derived gene context. A separate shared
    encoder broadcasts target features to every node. Their shared decoder
    outputs mean normalized log-expression differences, not causal propagation.
    No number of nodes/targets is baked into trainable parameter shapes.
    """

    def __init__(self, config: GraphSAGEConfig | None = None):
        super().__init__()
        self.config = config or GraphSAGEConfig()
        c = self.config
        self.node_encoder = nn.Sequential(nn.Linear(c.input_dim, c.hidden_dim), nn.ReLU())
        self.graph_layer = SignedSAGEConv(c.hidden_dim, c.hidden_dim)
        self.graph_dropout = nn.Dropout(c.dropout)
        self.condition_encoder = nn.Sequential(nn.Linear(c.input_dim, c.condition_dim), nn.ReLU())
        self.response_decoder = nn.Sequential(
            nn.Linear(c.hidden_dim + c.condition_dim, c.decoder_hidden_dim),
            nn.ReLU(), nn.Dropout(c.dropout), nn.Linear(c.decoder_hidden_dim, 1),
        )

    def _validate_features(self, x: torch.Tensor, label: str) -> None:
        if x.ndim != 2 or x.shape[0] < 1 or x.shape[1] != self.config.input_dim:
            raise ValueError(f"{label} must be nonempty [rows, {self.config.input_dim}]")
        if x.device.type != "cpu" or not x.is_floating_point():
            raise ValueError(f"{label} must be floating CPU tensors")
        if not torch.isfinite(x).all():
            raise ValueError(f"{label} contains NaN or Inf")

    def encode_nodes(self, node_features: torch.Tensor, graph: SignedGraphChannels) -> torch.Tensor:
        self._validate_features(node_features, "node_features")
        return self.graph_dropout(self.graph_layer(self.node_encoder(node_features), graph))

    def encode_condition(self, target_features: torch.Tensor) -> torch.Tensor:
        self._validate_features(target_features, "target_features")
        return self.condition_encoder(target_features)

    def decode_response(self, node_context: torch.Tensor, condition: torch.Tensor) -> torch.Tensor:
        batch_size, n_nodes = condition.shape[0], node_context.shape[0]
        # expand is a view; only the small B x N x (hidden+condition) concat is allocated.
        combined = torch.cat([
            node_context.unsqueeze(0).expand(batch_size, -1, -1),
            condition.unsqueeze(1).expand(-1, n_nodes, -1),
        ], dim=-1)
        return self.response_decoder(combined).squeeze(-1)

    def forward(
        self, node_features: torch.Tensor, graph: SignedGraphChannels, target_features: torch.Tensor
    ) -> torch.Tensor:
        """Return [batch_of_targets, N] in the exact input node order.

        target_features may be a new [19] vector or [B,19] batch; no target ID
        vocabulary or training-target lookup exists inside this model.
        """
        if target_features.ndim == 1:
            target_features = target_features.unsqueeze(0)
        if node_features.dtype != target_features.dtype:
            raise ValueError("Node and target features must have the same floating dtype")
        return self.decode_response(
            self.encode_nodes(node_features, graph), self.encode_condition(target_features)
        )

    @property
    def parameter_count(self) -> int:
        return sum(p.numel() for p in self.parameters() if p.requires_grad)

    def configuration(self) -> dict:
        return asdict(self.config)
