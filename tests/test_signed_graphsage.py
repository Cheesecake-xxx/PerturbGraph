"""Behavioral and gradient checks; all optimization uses synthetic data only."""
from pathlib import Path

import numpy as np
import pytest
import torch
from torch import nn

from perturbgraph.models.gnn import GraphSAGEConfig, PerturbationConditionedSignedGraphSAGE
from perturbgraph.models.gnn.checkpoint import load_checkpoint, save_checkpoint
from perturbgraph.models.layers import SignedSAGEConv, prepare_signed_graph
from perturbgraph.training.gnn_inputs import load_graphsage_inputs, validate_gene_order

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(autouse=True)
def cpu_reproducibility():
    torch.set_num_threads(4)
    torch.manual_seed(42)
    torch.use_deterministic_algorithms(True)


def example_graph(dtype=torch.float32):
    edges = torch.tensor([[0, 0, 0, 1, 3], [1, 2, 3, 0, 0]], dtype=torch.long)
    weights = torch.tensor([2., 6., -4., 1., -4.], dtype=dtype)
    return edges, weights, prepare_signed_graph(5, edges, weights)


def empty_graph(n, dtype=torch.float32):
    return prepare_signed_graph(n, torch.empty((2, 0), dtype=torch.long), torch.empty(0, dtype=dtype))


def small_model():
    return PerturbationConditionedSignedGraphSAGE(GraphSAGEConfig(
        input_dim=3, hidden_dim=8, condition_dim=4, decoder_hidden_dim=8, dropout=0.
    ))


def test_weighted_channels_and_parameter_gradients_are_separate():
    _, _, graph = example_graph()
    h = torch.tensor([[10.], [20.], [40.], [80.], [100.]], requires_grad=True)
    pos, neg = graph.aggregate(h)
    torch.testing.assert_close(pos[:, 0], torch.tensor([35., 10., 0., 0., 0.]))
    torch.testing.assert_close(neg[:, 0], torch.tensor([80., 0., 0., 10., 0.]))
    for channel in [graph.positive, graph.negative]:
        sums = torch.sparse.sum(channel, dim=1).to_dense()
        torch.testing.assert_close(sums[sums > 0], torch.ones_like(sums[sums > 0]))
    layer = SignedSAGEConv(1, 1)
    with torch.no_grad():
        layer.self_transform.weight.fill_(1.)
        layer.positive_transform.weight.fill_(2.)
        layer.negative_transform.weight.fill_(3.)
    result = layer(h, graph)
    torch.testing.assert_close(result[0], torch.tensor([320.]))
    result[0].sum().backward()
    torch.testing.assert_close(h.grad[:, 0], torch.tensor([1., .5, 1.5, 3., 0.]))
    assert all(p.grad is not None and torch.isfinite(p.grad).all() for p in layer.parameters())
    assert layer.positive_transform.weight.grad.abs().sum() > 0
    assert layer.negative_transform.weight.grad.abs().sum() > 0


def test_flipping_sign_moves_message_to_the_other_channel():
    edges, weights, original = example_graph()
    flipped_weights = weights.clone()
    flipped_weights[2] *= -1
    flipped = prepare_signed_graph(5, edges, flipped_weights)
    h = torch.tensor([[10.], [20.], [40.], [80.], [100.]])
    p0, n0 = original.aggregate(h)
    p1, n1 = flipped.aggregate(h)
    torch.testing.assert_close(p0[0], torch.tensor([35.]))
    torch.testing.assert_close(n0[0], torch.tensor([80.]))
    torch.testing.assert_close(p1[0], torch.tensor([50.]))
    torch.testing.assert_close(n1[0], torch.tensor([0.]))
    layer = SignedSAGEConv(1, 1)
    with torch.no_grad():
        layer.self_transform.weight.fill_(1.)
        layer.positive_transform.weight.fill_(2.)
        layer.negative_transform.weight.fill_(3.)
    assert not torch.equal(layer(h, original)[0], layer(h, flipped)[0])


def test_isolated_nodes_retain_self_branch_and_finite_zero_inputs():
    graph = empty_graph(4)
    h = torch.tensor([[0., 0.], [1., 2.], [3., 4.], [5., 6.]], requires_grad=True)
    pos, neg = graph.aggregate(h)
    assert torch.count_nonzero(pos) == torch.count_nonzero(neg) == 0
    layer = SignedSAGEConv(2, 2)
    with torch.no_grad():
        layer.self_transform.weight.copy_(torch.eye(2))
        layer.bias.fill_(.5)
    output = layer(h, graph)
    torch.testing.assert_close(output, h + .5)
    output.sum().backward()
    torch.testing.assert_close(h.grad, torch.ones_like(h))
    model = PerturbationConditionedSignedGraphSAGE().eval()
    assert torch.isfinite(model(torch.zeros(4, 19), graph, torch.zeros(19))).all()


def test_default_cpu_2000_output_backward_and_parameter_budget():
    model = PerturbationConditionedSignedGraphSAGE()
    x = torch.rand(2000, 19)
    graph = empty_graph(2000)
    output = model(x, graph, torch.rand(2, 19))
    assert output.shape == (2, 2000) and torch.isfinite(output).all()
    output.square().mean().backward()
    assert all(p.device.type == "cpu" and p.grad is not None and torch.isfinite(p.grad).all() for p in model.parameters())
    assert 5000 < model.parameter_count < 10000
    assert model.parameter_count == sum(p.numel() for p in model.parameters())
    assert not any(isinstance(module, nn.Embedding) for module in model.modules())


def test_target_features_control_all_nodes_without_graph_connections():
    model = small_model().eval()
    with torch.no_grad():
        for parameter in model.parameters():
            parameter.fill_(.1)
    x = torch.ones(5, 3)
    graph = empty_graph(5)
    first = model(x, graph, torch.zeros(3))
    target = torch.ones(1, 3, requires_grad=True)
    second = model(x, graph, target)
    assert (second > first).all()
    second.sum().backward()
    assert (target.grad > 0).all()


def test_identical_zero_target_features_cannot_encode_target_identity():
    model = small_model().eval()
    x = torch.rand(5, 3)
    x[:4] = 0  # Four feature-identical isolated output genes are also indistinguishable.
    result = model(x, empty_graph(5), torch.zeros(4, 3))
    for row in result[1:]:
        torch.testing.assert_close(row, result[0], rtol=0, atol=0)
    for column in range(1, 4):
        torch.testing.assert_close(result[:, column], result[:, 0], rtol=0, atol=0)
    assert not any("embedding" in name or "target_id" in name for name, _ in model.named_parameters())


def test_node_permutation_equivariance():
    edges, weights, graph = example_graph()
    model = small_model().eval()
    x = torch.rand(5, 3)
    targets = torch.rand(2, 3)
    original = model(x, graph, targets)
    permutation = torch.tensor([4, 2, 0, 3, 1])  # new index -> old index
    inverse = torch.empty_like(permutation)
    inverse[permutation] = torch.arange(5)
    permuted_graph = prepare_signed_graph(5, inverse[edges], weights)
    permuted = model(x[permutation], permuted_graph, targets)
    torch.testing.assert_close(permuted, original[:, permutation], rtol=1e-6, atol=1e-7)


def test_full_model_double_precision_finite_difference_gradient():
    _, _, graph = example_graph(dtype=torch.float64)
    model = small_model().double().eval()
    with torch.no_grad():
        for parameter in model.parameters():
            parameter.fill_(.05)  # stay away from ReLU nondifferentiable zero
    x = (torch.rand(5, 3, dtype=torch.float64) + .2).requires_grad_()
    targets = (torch.rand(2, 3, dtype=torch.float64) + .2).requires_grad_()
    assert torch.autograd.gradcheck(lambda a, b: model(a, graph, b), (x, targets), eps=1e-6, atol=1e-5, rtol=1e-3)


def test_synthetic_training_then_unseen_target_feature_inference():
    model = small_model()
    _, _, graph = example_graph()
    x = torch.rand(5, 3)
    conditions = torch.tensor([[.1, .2, .3], [.4, .5, .6]])
    labels = x[:, 0].unsqueeze(0) * .2 + conditions[:, :1] * .4
    optimizer = torch.optim.AdamW(model.parameters(), lr=.02, weight_decay=.01)
    initial = float(((model(x, graph, conditions) - labels) ** 2).mean().detach())
    for _ in range(40):
        optimizer.zero_grad()
        loss = ((model(x, graph, conditions) - labels) ** 2).mean()
        loss.backward()
        optimizer.step()
    model.eval()
    assert float(((model(x, graph, conditions) - labels) ** 2).mean().detach()) < initial
    unseen = torch.tensor([[.7, .2, .9]])
    assert not torch.eq(conditions, unseen).all(dim=1).any()
    prediction = model(x, graph, unseen)
    assert prediction.shape == (1, 5) and torch.isfinite(prediction).all()


def test_checkpoint_roundtrip_and_wrong_order_or_provenance_rejected(tmp_path):
    model = small_model().eval()
    _, _, graph = example_graph()
    x, target = torch.rand(5, 3), torch.rand(2, 3)
    ids, provenance = [f"gene{i}" for i in range(5)], {"graph_sha256": "synthetic-fixture"}
    path = tmp_path / "model.pt"
    save_checkpoint(path, model, ids, provenance, trained=False)
    loaded, metadata = load_checkpoint(path, expected_gene_ids=ids, expected_provenance=provenance)
    torch.testing.assert_close(model(x, graph, target), loaded(x, graph, target), rtol=0, atol=0)
    assert metadata["trained"] is False
    with pytest.raises(ValueError, match="order"):
        load_checkpoint(path, expected_gene_ids=ids[::-1])
    with pytest.raises(ValueError, match="provenance"):
        load_checkpoint(path, expected_provenance={"graph_sha256": "different"})


def test_same_seed_reproduces_model_and_outputs():
    x, target = torch.rand(5, 3), torch.rand(3)
    graph = empty_graph(5)
    torch.manual_seed(123)
    first = small_model().eval()(x, graph, target)
    torch.manual_seed(123)
    second = small_model().eval()(x, graph, target)
    torch.testing.assert_close(first, second, rtol=0, atol=0)


@pytest.mark.parametrize("case", ["duplicate", "self_loop", "nan", "inf", "zero", "out_of_bounds"])
def test_invalid_edges_are_rejected(case):
    edges = torch.tensor([[0], [1]])
    weights = torch.tensor([1.])
    if case == "duplicate":
        edges, weights = edges.repeat(1, 2), weights.repeat(2)
    elif case == "self_loop":
        edges = torch.tensor([[0], [0]])
    elif case in ("nan", "inf"):
        weights[0] = float(case)
    elif case == "zero":
        weights[0] = 0
    else:
        edges[1, 0] = 3
    with pytest.raises(ValueError):
        prepare_signed_graph(3, edges, weights)


@pytest.mark.parametrize("bad_value", [float("nan"), float("inf")])
def test_nonfinite_node_and_target_features_are_rejected(bad_value):
    model = small_model()
    x, target = torch.ones(5, 3), torch.ones(1, 3)
    target[0, 0] = bad_value
    with pytest.raises(ValueError, match="NaN or Inf"):
        model(x, empty_graph(5), target)
    target[0, 0], x[0, 0] = 1., bad_value
    with pytest.raises(ValueError, match="NaN or Inf"):
        model(x, empty_graph(5), target)


def test_real_feature_scaler_and_graph_order_without_response_access(monkeypatch):
    original_load = np.load
    def guarded_load(path, *args, **kwargs):
        assert "response" not in str(path).lower()
        return original_load(path, *args, **kwargs)
    monkeypatch.setattr(np, "load", guarded_load)
    inputs = load_graphsage_inputs(ROOT)
    assert inputs.node_features.shape == (2000, 19)
    assert inputs.graph.positive._nnz() == 3917 * 2
    assert inputs.graph.negative._nnz() == 679 * 2
    isolated = torch.sparse.sum(inputs.graph.positive, dim=1).to_dense().eq(0) & torch.sparse.sum(inputs.graph.negative, dim=1).to_dense().eq(0)
    assert int(isolated.sum()) == 1185
    assert torch.isfinite(inputs.node_features).all()
    genes = inputs.targets.set_index("target_standard").ensembl_id
    focus = [inputs.gene_ids.index(genes[name]) for name in ["FOXF1", "HOXA13", "MAP2K6", "PTPN13"]]
    assert (inputs.raw_features[focus] == 0).all() and isolated[focus].all()
    for row in inputs.node_features[focus[1:]]:
        torch.testing.assert_close(row, inputs.node_features[focus[0]], rtol=0, atol=0)
    with pytest.raises(ValueError, match="order"):
        validate_gene_order(inputs.gene_ids, inputs.gene_ids[::-1])
