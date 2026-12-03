"""Separate positive/negative weighted neighborhoods; no causal edge semantics."""
from dataclasses import dataclass

import torch
from torch import nn
from torch.nn import functional as F


@dataclass(frozen=True)
class SignedGraphChannels:
    """Fixed sparse COO row-normalized channels, row=receiver, column=sender.

    Each nonempty row sums to one *within its own sign channel*. Empty rows
    contain no stored entries, so sparse multiplication returns exact zeros.
    The matrices are runtime views, never edits to the original signed graph.
    """

    positive: torch.Tensor
    negative: torch.Tensor

    @property
    def num_nodes(self) -> int:
        return self.positive.shape[0]

    def aggregate(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        if h.ndim != 2 or h.shape[0] != self.num_nodes:
            raise ValueError("Expected node representations with shape [N, hidden]")
        if h.device.type != "cpu" or h.dtype != self.positive.dtype:
            raise ValueError("CPU node representations must match graph floating dtype")
        if not torch.isfinite(h).all():
            raise ValueError("Node representations contain NaN or Inf")
        return torch.sparse.mm(self.positive, h), torch.sparse.mm(self.negative, h)


def prepare_signed_graph(
    num_nodes: int, edge_index: torch.Tensor, correlation: torch.Tensor
) -> SignedGraphChannels:
    """Prepare a fixed graph once; do not silently duplicate/reverse input edges.

    Undirected inputs must supply both orientations (as the formal CSR does).
    Self-loops, duplicate directed pairs and zero/nonfinite coefficients are
    rejected. Negative magnitudes are confined to the negative channel; they
    never enter the positive channel or a signed normalization denominator.
    """
    if not isinstance(num_nodes, int) or num_nodes < 1:
        raise ValueError("num_nodes must be a positive integer")
    if edge_index.device.type != "cpu" or correlation.device.type != "cpu":
        raise ValueError("This implementation requires CPU graph tensors")
    if edge_index.dtype != torch.long or edge_index.ndim != 2 or edge_index.shape[0] != 2:
        raise ValueError("edge_index must be int64 [2, directed_edges]")
    if correlation.ndim != 1 or correlation.numel() != edge_index.shape[1]:
        raise ValueError("Each directed edge needs one correlation")
    if correlation.dtype not in (torch.float32, torch.float64):
        raise ValueError("Correlations must be float32 or float64")
    if not torch.isfinite(correlation).all() or (correlation == 0).any():
        raise ValueError("Correlations must be finite and nonzero")
    if edge_index.numel() and (edge_index.min() < 0 or edge_index.max() >= num_nodes):
        raise ValueError("Graph index outside node panel")
    row, col = edge_index
    if (row == col).any():
        raise ValueError("Self-loops are not allowed; use the explicit self branch")
    if torch.unique(row * num_nodes + col).numel() != correlation.numel():
        raise ValueError("Duplicate directed graph edges")

    def channel(mask: torch.Tensor) -> torch.Tensor:
        indices = edge_index[:, mask].detach().clone()
        weights = correlation[mask].detach().abs().clone()
        totals = torch.zeros(num_nodes, dtype=weights.dtype, device="cpu")
        totals.index_add_(0, indices[0], weights)
        # Only stored entries are divided: their row total is strictly positive.
        normalized = weights / totals[indices[0]]
        return torch.sparse_coo_tensor(
            indices, normalized, (num_nodes, num_nodes), device="cpu",
            dtype=weights.dtype, check_invariants=True
        ).coalesce()

    return SignedGraphChannels(channel(correlation > 0), channel(correlation < 0))


class SignedSAGEConv(nn.Module):
    """ReLU(W_self h + W_pos mean_pos + W_neg mean_neg + bias).

    Independent shared transformations preserve the sign category without
    assuming negative coexpression is a causal inhibitory relationship.
    """

    def __init__(self, in_features: int, out_features: int):
        super().__init__()
        self.self_transform = nn.Linear(in_features, out_features, bias=False)
        self.positive_transform = nn.Linear(in_features, out_features, bias=False)
        self.negative_transform = nn.Linear(in_features, out_features, bias=False)
        self.bias = nn.Parameter(torch.zeros(out_features))

    def forward(self, h: torch.Tensor, graph: SignedGraphChannels) -> torch.Tensor:
        positive, negative = graph.aggregate(h)
        return F.relu(
            self.self_transform(h) + self.positive_transform(positive)
            + self.negative_transform(negative) + self.bias
        )
