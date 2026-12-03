"""Integration checks of the audit against immutable, real stage 2/4 inputs."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports/stage4_5"
DATA = ROOT / "data/processed/norman2019-v1"


def read(path):
    return pd.read_csv(path, sep="\t")


def test_target_mapping_and_coverage_use_fixed_split():
    original = read(DATA / "target-splits.tsv").set_index("ensembl_id")
    audited = read(OUT / "target-node-audit.tsv").set_index("ensembl_id")
    assert original.index.is_unique and audited.index.is_unique
    assert original.split.to_dict() == audited.split.to_dict()
    summary = read(OUT / "target-coverage-by-split.tsv").set_index("split")
    for split, n in [("train", 73), ("validation", 16), ("test", 15)]:
        subset = audited.loc[audited.split.eq(split)]
        assert len(subset) == n == summary.loc[split, "targets"]
        assert subset.pearson_degree.gt(0).sum() == summary.loc[split, "nonisolated"]
        assert subset.pearson_degree.eq(0).sum() == summary.loc[split, "isolated"]


def test_node_degrees_components_and_gene_order_match_formal_graph():
    audited = read(OUT / "node-structure-audit.tsv")
    original = read(DATA / "graphs/gene_nodes.tsv")
    panel = read(DATA / "gene-panel.tsv")
    a = sparse.load_npz(DATA / "graphs/graph_pearson.npz")
    assert audited.gene_id.tolist() == original.gene_id.tolist() == panel.gene_id.tolist()
    assert len(audited) == 2000 and a.shape == (2000, 2000)
    assert np.array_equal(np.diff(a.indptr), audited.degree_after_stability)
    assert np.array_equal(np.asarray((a > 0).sum(axis=1)).ravel(), audited.positive_degree)
    assert np.array_equal(np.asarray((a < 0).sum(axis=1)).ravel(), audited.negative_degree)
    count, labels = connected_components(a, directed=False)
    assert np.array_equal(np.bincount(labels)[labels], audited.component_size)
    assert read(OUT / "component-sizes.tsv").shape[0] == count
    numeric = audited.select_dtypes(include="number")
    assert np.isfinite(numeric.to_numpy()).all()


def test_isolate_attribution_and_zero_feature_targets():
    nodes = read(OUT / "node-structure-audit.tsv")
    isolated = nodes.loc[nodes.degree_after_stability.eq(0)]
    assert read(OUT / "isolation-sources.tsv").n_nodes.sum() == len(isolated)
    unstable = isolated.loc[isolated.pearson_isolation_reason.eq("not_stably_selected")]
    threshold = isolated.loc[isolated.pearson_isolation_reason.eq("below_fixed_correlation_threshold")]
    assert unstable.degree_before_stability.gt(0).all()
    assert threshold.degree_before_stability.eq(0).all()
    assert threshold.pearson_max_abs_supported_correlation.lt(.1).all()
    assert nodes.degree_before_stability.ge(nodes.degree_after_stability).all()
    focus = read(OUT / "four-focus-targets.tsv")
    assert set(focus.target_standard) == {"FOXF1", "HOXA13", "MAP2K6", "PTPN13"}
    assert focus.detected_cells.eq(0).all() and focus.pearson_degree.eq(0).all()
    assert focus.all_19_control_features_zero.all()


def test_all_existing_candidates_reconcile_and_stability_only_removes_edges():
    comparison = read(OUT / "candidate-comparison.tsv")
    coverage = read(OUT / "candidate-target-coverage.tsv")
    assert len(comparison) == 24 and len(coverage) == 72
    for (method, k, strategy), group in comparison.groupby(["method", "k", "strategy"]):
        group = group.set_index("stage")
        assert group.loc["stable", "n_edges"] <= group.loc["topk", "n_edges"]
        assert group.loc["stable", "isolated"] >= group.loc["topk", "isolated"]
        edges = read(ROOT / f"reports/stage4/candidate-edges/{method}-k{k}-{strategy}.tsv")
        for stage in ["topk", "stable"]:
            subset = edges if stage == "topk" else edges.loc[edges.stable]
            degree = np.bincount(np.r_[subset.source_index, subset.target_index], minlength=2000)
            assert len(subset) == group.loc[stage, "n_edges"]
            assert (degree == 0).sum() == group.loc[stage, "isolated"]
            split_rows = coverage.loc[coverage.graph.eq(f"{method}-k{k}-{strategy}-{stage}")]
            assert split_rows.nonisolated.sum() == group.loc[stage, "covered_targets"]


def test_legacy_integrity_and_no_response_arrays_in_parsed_inputs():
    before = json.loads((OUT / "legacy-sha256-before.json").read_text(encoding="utf-8"))
    after = json.loads((OUT / "legacy-sha256-after.json").read_text(encoding="utf-8"))
    assert before == after
    for path, expected in before.items():
        digest = hashlib.sha256()
        with (ROOT / path).open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
        assert digest.hexdigest() == expected, path
    access = json.loads((OUT / "data-access-audit.json").read_text(encoding="utf-8"))
    assert not any("response" in path or "validation/" in path for path in access["parsed_inputs"])
    assert json.loads((OUT / "validation.json").read_text(encoding="utf-8"))["status"] == "passed"
