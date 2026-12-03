"""Read existing graph artifacts only; write a phase 4.5 suitability audit.

No expression response archive is decoded. Candidate edges are existing phase 4
outputs: this script measures their structure and never selects new edges.
"""
from pathlib import Path
import hashlib
import json
import platform
import time

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports/stage4_5"
DATA = ROOT / "data/processed/norman2019-v1"
GRAPHS = DATA / "graphs"
SPLITS = ["train", "validation", "test"]
READS = []


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path):
    READS.append(path.relative_to(ROOT).as_posix())
    return pd.read_csv(path, sep="\t")


def save_json(name, value):
    (OUT / name).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def save_tsv(name, value):
    value.to_csv(OUT / name, sep="\t", index=False)


def table(frame):
    def fmt(value):
        return f"{value:.4f}" if isinstance(value, (float, np.floating)) else str(value)
    return "\n".join(["| " + " | ".join(map(str, frame.columns)) + " |",
                      "| " + " | ".join(["---"] * len(frame.columns)) + " |"] +
                     ["| " + " | ".join(fmt(v) for v in row) + " |" for row in frame.itertuples(index=False, name=None)])


def snapshot():
    """Hash old artifacts as opaque bytes, including sealed response archives."""
    paths = set()
    for folder in [DATA, ROOT / "reports/stage2", ROOT / "reports/stage3", ROOT / "reports/stage4", ROOT / "artifacts/stage3"]:
        paths.update(p for p in folder.rglob("*") if p.is_file())
    for stage in [2, 3, 4]:
        manifest = ROOT / f"reports/stage{stage}/artifact-sha256.json"
        expected = json.loads(manifest.read_text(encoding="utf-8"))
        for relative, digest in expected.items():
            path = ROOT / relative
            assert sha(path) == digest, f"Existing stage {stage} hash mismatch: {relative}"
            paths.add(path)
    return {p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(paths)}


def measure(n, edges):
    i = edges.source_index.to_numpy(dtype=int)
    j = edges.target_index.to_numpy(dtype=int)
    w = edges.correlation.to_numpy(dtype=float)
    assert np.isfinite(w).all() and (i < j).all()
    assert np.unique(i * n + j).size == len(i)
    a = sparse.csr_matrix((np.r_[w, w], (np.r_[i, j], np.r_[j, i])), shape=(n, n))
    degree = np.diff(a.indptr)
    count, labels = connected_components(a, directed=False)
    sizes = np.bincount(labels)
    return a, degree, labels, sizes, {
        "n_edges": len(edges), "n_positive": int((w > 0).sum()), "n_negative": int((w < 0).sum()),
        "mean_degree": float(degree.mean()), "max_degree": int(degree.max()),
        "isolated": int((degree == 0).sum()), "isolated_percent": float((degree == 0).mean() * 100),
        "components": count, "largest_component": int(sizes.max()),
        "density": float(2 * len(edges) / (n * (n - 1))),
        "median_edge_selection_frequency": float(edges.selection_frequency.median()),
        "minimum_edge_selection_frequency": float(edges.selection_frequency.min()),
        "median_edge_sign_agreement": float(edges.sign_agreement.median()),
        "stable_edge_fraction": float(edges.stable.mean()),
    }


def coverage(targets, degree, graph_name):
    rows = []
    for split in SPLITS:
        values = degree[targets.loc[targets.split.eq(split), "node_index"].to_numpy(dtype=int)]
        rows.append({"graph": graph_name, "split": split, "targets": len(values),
                     "nonisolated": int((values > 0).sum()), "isolated": int((values == 0).sum()),
                     "coverage_percent": float((values > 0).mean() * 100),
                     "isolated_percent": float((values == 0).mean() * 100),
                     "mean_degree": float(values.mean()), "q25_degree": float(np.quantile(values, .25)),
                     "median_degree": float(np.median(values)), "q75_degree": float(np.quantile(values, .75)),
                     "q90_degree": float(np.quantile(values, .9)), "max_degree": int(values.max())})
    return rows


def main():
    start = time.perf_counter()
    OUT.mkdir(parents=True, exist_ok=True)
    before = snapshot()
    save_json("legacy-sha256-before.json", before)
    cfg = json.loads((ROOT / "configs/stage4.json").read_text(encoding="utf-8"))
    metadata = json.loads((GRAPHS / "graph_metadata.json").read_text(encoding="utf-8"))
    assert metadata["main_graph"]["candidate"] == "pearson-k12-union"
    nodes = read_tsv(GRAPHS / "gene_nodes.tsv")
    panel = read_tsv(DATA / "gene-panel.tsv")
    split_table = read_tsv(DATA / "target-splits.tsv")
    assert len(nodes) == 2000 and nodes.gene_id.tolist() == panel.gene_id.tolist()
    assert nodes.node_index.tolist() == list(range(2000))
    assert split_table.ensembl_id.is_unique and split_table.groupby("split").size().to_dict() == {"train": 73, "validation": 16, "test": 15}
    targets = split_table.merge(nodes, left_on="ensembl_id", right_on="gene_id", validate="one_to_one")
    assert len(targets) == 104
    comparisons, coverages = [], []
    candidate_degrees = {}
    main_matrix = None
    for method in ["pearson", "spearman"]:
        for k in [8, 12, 16]:
            for strategy in ["mutual", "union"]:
                name = f"{method}-k{k}-{strategy}"
                edges = read_tsv(ROOT / f"reports/stage4/candidate-edges/{name}.tsv")
                assert edges.stable.dtype == bool
                assert np.array_equal(edges.stable, (edges.selection_frequency >= cfg["minimum_edge_selection_frequency"]) & (edges.sign_agreement >= cfg["minimum_sign_agreement"]))
                assert (edges.correlation.abs() >= cfg["minimum_absolute_correlation"]).all()
                for stage, frame in [("topk", edges), ("stable", edges.loc[edges.stable])]:
                    a, degree, labels, sizes, stats = measure(len(nodes), frame)
                    full_name = f"{name}-{stage}"
                    candidate_degrees[full_name] = degree
                    cov = coverage(targets, degree, full_name)
                    comparisons.append({"graph": full_name, "method": method, "k": k, "strategy": strategy, "stage": stage, **stats,
                                        "covered_targets": sum(row["nonisolated"] for row in cov),
                                        **{row["split"] + "_covered": row["nonisolated"] for row in cov}})
                    coverages.extend(cov)
                    if k == 12 and strategy == "union" and stage == "stable":
                        official = sparse.load_npz(GRAPHS / f"graph_{method}.npz")
                        READS.append(f"data/processed/norman2019-v1/graphs/graph_{method}.npz")
                        difference = official - a
                        assert official.shape == (2000, 2000) and (difference.nnz == 0 or abs(difference.data).max() < 1e-15)
                        assert np.array_equal(degree, nodes[method + "_degree"])
                        assert (a - a.T).nnz == 0 and (a.diagonal() == 0).all()
                        if method == "pearson":
                            main_matrix, main_labels, main_sizes = official, labels, sizes
    comparison = pd.DataFrame(comparisons)
    all_coverage = pd.DataFrame(coverages)
    main_name = "pearson-k12-union-stable"
    degree = np.diff(main_matrix.indptr)
    pre_degree = candidate_degrees["pearson-k12-union-topk"]
    main_coverage = all_coverage.loc[all_coverage.graph.eq(main_name)].reset_index(drop=True)
    save_tsv("target-coverage-by-split.tsv", main_coverage)
    save_tsv("candidate-comparison.tsv", comparison)
    save_tsv("candidate-target-coverage.tsv", all_coverage)
    degree = np.diff(main_matrix.indptr)
    target_degree_rows, overlap_rows = [], []
    target_indices = targets.node_index.to_numpy(dtype=int)
    main_covered = degree[target_indices] > 0
    for name, candidate_degree in candidate_degrees.items():
        covered = candidate_degree[target_indices] > 0
        added = targets.loc[covered & ~main_covered, "target_standard"].tolist()
        lost = targets.loc[~covered & main_covered, "target_standard"].tolist()
        overlap_rows.append({"graph": name, "node_coverage_jaccard_to_main": float(((degree > 0) & (candidate_degree > 0)).sum() / ((degree > 0) | (candidate_degree > 0)).sum()),
                             "additional_covered_targets": ";".join(added), "lost_covered_targets": ";".join(lost)})
        for row, d in zip(targets.itertuples(), candidate_degree[target_indices], strict=True):
            target_degree_rows.append({"graph": name, "target_standard": row.target_standard, "gene_id": row.gene_id,
                                       "split": row.split, "degree": int(d)})
    save_tsv("candidate-coverage-vs-main.tsv", pd.DataFrame(overlap_rows))
    save_tsv("candidate-target-degrees.tsv", pd.DataFrame(target_degree_rows))
    for k in [8, 16]:
        assert np.array_equal(candidate_degrees[f"pearson-k{k}-union-stable"] > 0, degree > 0)

    positive_degree = np.asarray((main_matrix > 0).sum(axis=1)).ravel().astype(int)
    negative_degree = np.asarray((main_matrix < 0).sum(axis=1)).ravel().astype(int)
    assert np.array_equal(degree, positive_degree + negative_degree)
    nodes["degree_before_stability"] = pre_degree
    nodes["degree_after_stability"] = degree
    nodes["removed_incident_edges"] = pre_degree - degree
    nodes["positive_degree"] = positive_degree
    nodes["negative_degree"] = negative_degree
    nodes["component_id"] = main_labels
    nodes["component_size"] = main_sizes[main_labels]
    nodes["in_largest_component"] = main_labels == int(main_sizes.argmax())
    # Mutually exclusive attribution: nodes remain in the graph; only edges disappear.
    reason = nodes.pearson_isolation_reason
    assert (nodes.loc[reason.eq("not_stably_selected"), "degree_before_stability"] > 0).all()
    assert (nodes.loc[reason.eq("below_fixed_correlation_threshold"), "degree_before_stability"] == 0).all()
    assert (nodes.loc[reason.eq("below_fixed_correlation_threshold"), "pearson_max_abs_supported_correlation"] < .1).all()
    assert (degree[~nodes.pearson_eligible] == 0).all()
    assert np.array_equal(reason.ne("connected"), degree == 0)
    save_tsv("node-structure-audit.tsv", nodes)
    targets = split_table.merge(nodes, left_on="ensembl_id", right_on="gene_id", validate="one_to_one")
    for hops in [1, 2]:
        reaches = []
        for node in targets.node_index:
            reached = {int(node)}
            frontier = reached.copy()
            for _ in range(hops):
                nxt = set()
                for v in frontier:
                    nxt.update(main_matrix.indices[main_matrix.indptr[v]:main_matrix.indptr[v + 1]].tolist())
                frontier = nxt - reached
                reached.update(nxt)
            reaches.append(len(reached))
        targets[f"reachable_nodes_within_{hops}_hops_including_self"] = reaches
    with np.load(ROOT / "artifacts/stage3/all-panel-gene-control-features.npz", allow_pickle=False) as data:
        assert nodes.gene_id.tolist() == data["gene_ids"].tolist()
        features = data["features"]
        assert features.shape == (2000, 19) and np.isfinite(features).all()
        targets["all_19_control_features_zero"] = (features[targets.node_index.to_numpy()] == 0).all(axis=1)
    READS.append("artifacts/stage3/all-panel-gene-control-features.npz")
    save_tsv("target-node-audit.tsv", targets)
    isolated_targets = targets.loc[targets.pearson_degree.eq(0)]
    save_tsv("isolated-targets.tsv", isolated_targets)
    focus = targets.loc[targets.target_standard.isin(["FOXF1", "HOXA13", "MAP2K6", "PTPN13"])]
    assert len(focus) == 4 and focus.detected_cells.eq(0).all() and focus.pearson_degree.eq(0).all() and focus.all_19_control_features_zero.all()
    save_tsv("four-focus-targets.tsv", focus)
    reasons = nodes.loc[degree == 0].groupby("pearson_isolation_reason").size().rename("n_nodes").reset_index()
    reasons["percent_of_panel"] = reasons.n_nodes / 20
    reasons["percent_of_isolates"] = reasons.n_nodes / (degree == 0).sum() * 100
    save_tsv("isolation-sources.tsv", reasons)
    target_reasons = pd.crosstab(isolated_targets.pearson_isolation_reason, isolated_targets.split).reindex(columns=SPLITS, fill_value=0).reset_index()
    save_tsv("target-isolation-sources.tsv", target_reasons)
    bins = pd.cut(nodes.detected_cells, [-1, 0, 19, 49, 249, 999, 5090], labels=["0", "1-19", "20-49", "50-249", "250-999", "1000-5090"])
    low_expression = nodes.assign(detection_bin=bins, isolated=degree == 0).groupby("detection_bin", observed=True).agg(
        n_genes=("gene_id", "size"), isolated=("isolated", "sum"), mean_degree=("pearson_degree", "mean"),
        median_mean_log_expression=("mean_log_expression", "median")).reset_index()
    low_expression["isolated_percent"] = low_expression.isolated / low_expression.n_genes * 100
    save_tsv("detection-isolation-summary.tsv", low_expression)
    quantiles = [0, .25, .5, .75, .9, .95, .99, 1]
    quantile_rows = []
    for name, values in [("all_nodes", degree), ("nonisolated_nodes", degree[degree > 0])] + [(s, targets.loc[targets.split.eq(s), "pearson_degree"].to_numpy()) for s in SPLITS]:
        quantile_rows.append({"group": name, "n": len(values), **{f"q{q:g}": float(np.quantile(values, q)) for q in quantiles}})
    degree_quantiles = pd.DataFrame(quantile_rows)
    save_tsv("degree-quantiles.tsv", degree_quantiles)
    save_tsv("degree-histogram.tsv", pd.Series(degree).value_counts().sort_index().rename_axis("degree").reset_index(name="n_nodes"))
    save_tsv("component-sizes.tsv", pd.DataFrame({"component_id": np.arange(len(main_sizes)), "n_nodes": main_sizes}).sort_values("n_nodes", ascending=False))

    # Fixed-label null: metadata-only diagnostic, not a model/graph-selection rule.
    values = np.concatenate([targets.loc[targets.split.eq(s), "pearson_degree"].to_numpy() for s in SPLITS])
    indices = [slice(0, 73), slice(73, 89), slice(89, 104)]
    def contrast(d):
        return np.array([np.ptp([(d[ix] == 0).mean() for ix in indices]), np.ptp([np.log1p(d[ix]).mean() for ix in indices])])
    observed = contrast(values)
    rng = np.random.default_rng(42)
    exceed = np.zeros(2, dtype=int)
    for _ in range(10000):
        exceed += contrast(rng.permutation(values)) >= observed - 1e-15
    split_diagnostic = {"seed": 42, "label_permutations": 10000,
                        "isolation_fraction_max_minus_min": float(observed[0]),
                        "isolation_permutation_p": float((exceed[0] + 1) / 10001),
                        "mean_log1p_degree_max_minus_min": float(observed[1]),
                        "degree_permutation_p": float((exceed[1] + 1) / 10001),
                        "interpretation": "Exploratory label-exchangeability diagnostic; not proof of equal distributions or independent biological replication. No response labels used."}
    save_json("split-degree-diagnostic.json", split_diagnostic)
    sign_support = read_tsv(ROOT / "reports/stage4/pearson-final-edge-gemgroup-support.tsv")
    sign_stats = {"all_8_gemgroups_same_sign": int(sign_support.gemgroup_sign_agreement.eq(1).sum()),
                  "at_least_6_of_8_same_sign": int(sign_support.gemgroup_sign_agreement.ge(.75).sum()),
                  "fewer_than_4_of_8_same_sign": int(sign_support.gemgroup_sign_agreement.lt(.5).sum())}
    save_tsv("main-edge-cross-group-warnings.tsv", sign_support.loc[sign_support.gemgroup_sign_agreement.lt(.5)])
    positive_only = coverage(targets, positive_degree, "main-positive-only-runtime-view")
    save_json("positive-only-view.json", {"description": "Diagnostic edge mask only; no alternative graph file created",
                                         "edges": int((main_matrix.data > 0).sum() // 2),
                                         "isolated_nodes": int((positive_degree == 0).sum()), "split_coverage": positive_only})
    main_stats = comparison.loc[comparison.graph.eq(main_name)].iloc[0].to_dict()
    stage4_stats = read_tsv(ROOT / "reports/stage4/topk-comparison.tsv")
    for row in comparison.itertuples():
        previous = stage4_stats.loc[stage4_stats.method.eq(row.method) & stage4_stats.k.eq(row.k) & stage4_stats.strategy.eq(row.strategy) & stage4_stats.stage.eq(row.stage)].iloc[0]
        assert row.n_edges == previous.n_edges and row.isolated == previous.n_isolated and row.largest_component == previous.largest_component
    save_json("audit-summary.json", {"main_graph": main_stats, "split_coverage": main_coverage.to_dict(orient="records"),
                                     "isolation_sources": reasons.to_dict(orient="records"), "split_diagnostic": split_diagnostic,
                                     "gemgroup_sign_support": sign_stats,
                                     "nodes_losing_some_edges_but_remaining_connected": int(((pre_degree > degree) & (degree > 0)).sum()),
                                     "node_order_matches_phase2": True, "existing_candidate_graphs_measured": len(comparison)})

    intro = "本审计仅解析既有节点、目标划分、候选边、图矩阵和对照特征；未解码扰动响应归档。验证/测试目标仅用于身份和拓扑统计。未构图、补边、训练或修改旧产物。\n\n"
    report1 = "# 扰动目标图覆盖率\n\n" + intro + table(main_coverage.drop(columns="graph")) + "\n\n"
    report1 += f"非孤立共 {int((targets.pearson_degree > 0).sum())}/104；孤立 {len(isolated_targets)}/104。非孤立只表示至少有一个邻居，不保证具有可预测的扰动机制或两跳全局覆盖。\n\n"
    for split in SPLITS:
        report1 += f"{split} 孤立目标：" + "、".join(isolated_targets.loc[isolated_targets.split.eq(split), "target_standard"]) + "。\n\n"
    report1 += table(focus[["target_standard", "split", "detected_cells", "pearson_degree", "all_19_control_features_zero"]]) + "\n\n"
    report1 += f"各集合中位度均为0。孤立比例最大差 {observed[0]*100:.2f} 个百分点；固定集合大小、seed42的10000次标签置换：孤立比例差 p={split_diagnostic['isolation_permutation_p']:.4f}，均值log1p度差 p={split_diagnostic['degree_permutation_p']:.4f}。本次未发现明显的集合度数分布差异；这些是探索性结构诊断，不是等价性检验。15/16个留出目标样本很少，且hub明显影响算术平均。不能据此重新划分目标或调整正式图。\n\n完整104目标及每节点正负邻居、组件、1/2跳覆盖见 target-node-audit.tsv；全部候选的分集合覆盖见 candidate-target-coverage.tsv，逐目标邻居数见candidate-target-degrees.tsv。\n"
    (OUT / "01-target-coverage.md").write_text(report1, encoding="utf-8")

    report2 = "# 孤立节点来源\n\n" + intro + table(reasons) + "\n\n"
    report2 += f"1185/2000=59.25%，可互斥分解为：4个训练对照零表达、8个低检出支持、1077个有表达/合格但与其他合格节点最大绝对调整相关未达0.1、96个原有候选邻居但稳定性筛选后全部失去。其他原因0个。前两类合计12个表达支持不足节点，不等于1185个全为零表达。\n\n"
    report2 += f"主图筛选前已有 {int((pre_degree == 0).sum())} 个孤立节点；筛选后新增 {int(((pre_degree > 0) & (degree == 0)).sum())} 个。另有 {int(((pre_degree > degree) & (degree > 0)).sum())} 个节点失去部分边但仍连通，不能把它们也计为孤立来源。节点未被删除，稳定性只筛边。union策略下，合格且存在阈值以上邻居的节点至少保有一个筛选前候选边，因此此处没有额外的纯Top-K截断孤立类别。\n\n"
    report2 += "相关幅度不足与不稳定是不同证据。未达阈值不能推断为真实无生物作用，低检出会降低相关估计能力；稳定性未通过也不能直接认定为假边。已保留所有节点。\n\n" + table(target_reasons) + "\n\n" + table(low_expression) + "\n\n"
    report2 += "检出分箱只用于描述关系，不重新筛选基因；面板已受HVG与强制目标纳入规则影响，不能从这些比例推断全基因组规律。逐节点依据、筛选前后度数见 node-structure-audit.tsv。\n"
    report2 += "\n低基线表达的CRISPRa靶点仍可能产生真实诱导响应，因此对照图缺邻居不等同于实验目标无效，不建议仅因孤立删除目标。极少细胞检出的合格基因也可能因偶然共同检出而获得较大相关，80%重叠子采样不能代替独立重复；这限制图的生物解释。\n"
    (OUT / "02-isolation-sources.md").write_text(report2, encoding="utf-8")

    report3 = "# 正式图结构统计\n\n" + intro + table(comparison.loc[comparison.graph.eq(main_name), ["n_edges", "n_positive", "n_negative", "mean_degree", "max_degree", "isolated", "components", "largest_component", "density"]]) + "\n\n" + table(degree_quantiles) + "\n\n"
    report3 += f"度数是不同邻居数；无向边仅计一次，CSR存双向因此nnz={main_matrix.nnz}。密度分母为2000×1999/2；权重保留原始正负相关。孤立组件每个大小1，非平凡组件 {int((main_sizes > 1).sum())} 个，最大组件占全图 {main_sizes.max()/20:.2f}%。union的度数可超过K，最大144并非实现错误。\n\n"
    report3 += f"主图边在8组中全部同号 {sign_stats['all_8_gemgroups_same_sign']}/4596，至少6组同号 {sign_stats['at_least_6_of_8_same_sign']}/4596；少于4组同号 {sign_stats['fewer_than_4_of_8_same_sign']} 条。合并样本稳定不等于跨组普遍稳定。阶段4单组Pearson图Jaccard中位数约0.054，单组569–690细胞的采样噪声与组差混杂，不能将低重叠直接解释为生物异质性。\n\n"
    report3 += "所有2000节点的度数、正负邻居数量与组件见 node-structure-audit.tsv；精确直方图见 degree-histogram.tsv；组件大小见 component-sizes.tsv。低表达关联见02报告。未重新计算表达相关，复核的是现存图与边表的一致性。\n"
    report3 += f"\n若仅在运行时保留正边，孤立节点为 {int((positive_degree == 0).sum())} 个（完整带符号图1185个）；目标覆盖为训练 {positive_only[0]['nonisolated']}/73、验证 {positive_only[1]['nonisolated']}/16、测试 {positive_only[2]['nonisolated']}/15。见positive-only-view.json。这里只计算边掩码的结构影响，未保存或替换网络。跨组同号支持不足4组的50条边另列main-edge-cross-group-warnings.tsv，作为解释限制记录，未重新筛边。\n"
    (OUT / "03-graph-structure.md").write_text(report3, encoding="utf-8")

    columns = ["graph", "n_edges", "isolated", "components", "largest_component", "train_covered", "validation_covered", "test_covered", "median_edge_selection_frequency", "density"]
    report4 = "# 既有备选图比较\n\n" + intro + table(comparison[columns]) + "\n\n"
    report4 += "topk表示已经应用检出资格和|r|≥0.1、尚未应用稳定性筛选，绝不是未过滤的全连接图；stable表示同一批既有候选边进一步满足入选频率≥9/12及符号一致≥11/12。表中稳定性中位数不能替代边数、最低频率及跨组证据，后者详见完整TSV和阶段4边表。\n\n"
    report4 += "Pearson union K8/12/16的稳定图节点覆盖一致，增大K主要增加已连通节点的边，不能解决多数目标孤立。K8可作为更少边的后续对照；K16可作较多邻居对照。mutual更碎片化；Spearman总体更稀疏，不能仅凭稳健秩相关的名称宣称更合适。筛选前Pearson union虽然覆盖增加，但新增覆盖依赖未满足当前稳定性标准的边；只保留为研究候选，不替换主图或自动降低阈值。\n\n"
    report4 += "候选选择只能基于这些控制数据证据及后续训练/验证设计；测试目标身份覆盖统计不涉及响应，但也不应用作反复针对测试身份设计图的优化目标。本阶段保持Pearson K12 union正式主图不变，没有一个现存备选能消除低覆盖这一根本限制。\n"
    report4 += "\nK8/K16稳定union与主图的非孤立节点集合经逐一比较完全相同，并非仅总数相同。筛选前多覆盖的4个训练目标为CDKN1C、IER5L、SLC4A1、ZNF318，验证/测试覆盖没有增加。不同候选相对主图新增/失去的目标名称及节点覆盖Jaccard见candidate-coverage-vs-main.tsv。\n"
    (OUT / "04-alternative-graphs.md").write_text(report4, encoding="utf-8")

    # This is a design document only. No neural-network implementation is emitted.
    design = '''# GraphSAGE 架构设计建议

当前主图可作为受限的图先验实验输入，**不适合直接套用仅靠局部标记传播的普通GraphSAGE**。需要自分支、符号处理、空邻居行为及全局条件路径，且必须按覆盖层次报告效果；结构审计不能证明图将改善预测。

## 输入、条件与输出

保持2000节点原顺序。优先复用阶段3由5090个training-use对照计算的19维特征：均值、方差、检出率及16个对照SVD成分相关。沿用只在73个训练目标拟合的特征标准化；不要使用扰动响应、重新拟合面板或添加目标ID独热作为唯一输入。

可附加正/负度数log1p(d)/log(2000)、孤立标记、训练对照零表达标记，共23个静态维度；再附加逐节点扰动标记m_v=1[v=t]，总24维。CRISPRa类型本数据中固定，不学习敲低或剂量效果。将目标的19维对照描述通过共享19→16编码器生成全局条件c_t，广播至每个输出节点的共享解码器，避免远于两跳或不同组件的输出完全收不到目标条件。

输出每节点一个平均log1p标准化表达变化，严格遵守阶段2定义；不是原始UMI变化、细胞级配对或log2 fold change。可采用训练集mean-response作为冻结的2000维基线缓冲量，预测共享残差并将最后一层零初始化，以训练均值起步；缓冲量只来自73个训练响应，不是每目标自由参数。输出仍为2000维。

## 三种符号方案

| 方案 | 聚合定义 | 优势 | 限制与用途 |
| --- | --- | --- | --- |
| 正负双通道（推荐） | 分别对r>0与r<0邻居用abs(r)归一化加权均值，再用不同共享变换 | 保留边的符号类别，不强制负相关等于反向因果作用 | 每层三个矩阵含self，参数稍多但仍很小 |
| 仅正边 | 只在正边上计算加权均值 | 实现简单，适合作为符号消融 | 丢弃679条负边，只在运行时生成视图，不能覆盖正式文件；孤立数可能增加 |
| 单通道带符号聚合 | m=Σr_uv h_u / Σabs(r_uv) | 更少参数，保留代数符号 | 正负消息可能抵消，并额外假定负相关应反转嵌入，不保证生物学成立 |

推荐双通道：m_v^+=Σ_{r>0}abs(r)h_u/Σ_{r>0}abs(r)，m_v^-=Σ_{r<0}abs(r)h_u/Σ_{r<0}abs(r)；空通道输出精确零。h'_v=ReLU(W_self h_v + W_pos m_v^+ + W_neg m_v^- + b)。归一化分母必须是对应通道的绝对权重和，不可用正负代数和作分母。通道类别保留负边语义，W_neg学习其用途，不把负相关当作激活/抑制因果标签。

这是GraphSAGE式共享self/邻居聚合的带符号改造设计，不声称等同于原始GraphSAGE或某一已发表signed GCN。原始GraphSAGE通过节点自身表示和聚合邻居构建新表示：[Hamilton等，2017原论文](https://proceedings.neurips.cc/paper/2017/file/5dd9db5e033da9c6fb5ba83c7a7ebea9-Paper.pdf)。带符号图需要专门处理正负关系的先例见[Derr等，2018原论文](https://arxiv.org/abs/1808.06354)；其社会网络平衡理论不能直接当作共表达生物机制，本设计不引入该假设。

## 孤立节点、自特征与传播范围

保留显式W_self路径，空邻居两通道为零，禁止除零。模型中的self计算不是向正式邻接文件添加自环，也不把孤立节点重新统计为非孤立。孤立输出节点仍可通过自身特征和广播的c_t预测条件响应；孤立目标的局部扰动标记只能作用于它自身，广播路径提供其余节点的条件信号，但这部分能力来自共享非图解码器。

FOXF1、HOXA13、MAP2K6、PTPN13既是孤立节点，又有相同的全零19维特征和相同结构特征。共享模型无法恢复它们的目标特异生物信息；局部标记只能区分“当前被标记的输出位置”，不能解释其对其余1996个节点的特异差别。应标注输入信息不足，不能通过补边、随机特征或专有ID记忆隐藏该问题。全局条件也不能凭空区分它们。后续若引入独立且可靠的生物注释，需要另行批准和防泄漏评估。

使用完整稀疏图的确定性加权聚合即可，2000节点和9192个有向存储项无需随机邻居采样或GPU专用框架。对hub用通道归一化控制幅度，先不引入注意力或可学习边权。消息传播范围为层数跳，不能声称1–2层能覆盖772节点大组件；逐目标1/2跳节点数见target-node-audit.tsv。

## 小样本预算与训练建议（未执行）

先用隐藏维32、1层消息传递；最多比较2层，16维仅作更小容量备选。23维静态特征加标记→32，单层双通道含self为3×32²+32=3104参数；目标19→16为320；解码器[32维节点+16维目标+1标记]→32→1为1633。加节点编码800，1层共5857参数，2层8961参数。这里是上述指定结构的解析预算，不是已实现/运行统计，不含可选额外层；冻结均值向量不计可训练参数。上限建议1万，无每目标嵌入表、无2000×2000自由输出矩阵。

Dropout先固定0.2，AdamW weight decay先固定0.01、lr 0.001；如需调整，仅在预先限定的小范围0.1/0.2和0.001/0.01内使用训练/验证。按扰动目标平均MSE或Huber损失，不能按基因/细胞把监督样本数扩成2000或更多；有效独立条件只有73，gene输出相关，guide不是细胞数个生物重复。

CPU建议每批4–8个完整目标图或73目标梯度累积，最多300轮、验证早停patience30并恢复最佳状态。共享归一化邻接预计算一次；固定种子42，并可用另两个预先指定种子检查方差，报告所有运行而非挑最优种子。资源和耗时待实际运行测量，不承诺提升。

下一阶段最小对照：阶段3冻结Mean-response/MLP；同样参数预算与全局条件的无图模型；双通道主图；仅正边或单通道符号消融；需要时K8同等预算对照。验证指标仍按16目标宏平均，并附连通4目标/孤立12目标分层与逐目标结果，不能只汇报较有利子集。测试15目标响应继续封存，最终方案锁定后统一评估。当前阶段无训练、无调参、无模型代码。
'''
    (OUT / "05-graphsage-design.md").write_text(design, encoding="utf-8")
    after = snapshot()
    assert before == after, "A legacy artifact changed during the audit"
    save_json("legacy-sha256-after.json", after)
    save_json("data-access-audit.json", {"parsed_inputs": sorted(set(READS)),
                                       "other_json_inputs": ["configs/stage4.json", "data/processed/norman2019-v1/graphs/graph_metadata.json"],
                                       "response_archives": "Only opaque-byte integrity hashing; no response array decoded or used", "legacy_files_unchanged": len(before)})
    save_json("validation.json", {"status": "passed", "node_order_matches_phase2": True,
                                 "all_104_targets_joined_one_to_one": True, "all_24_existing_graphs_measured": True,
                                 "formal_adjacencies_match_existing_candidate_edges": True,
                                 "isolation_reasons_reconcile_with_pre_and_post_degrees": True,
                                 "old_artifacts_sha256_unchanged": True, "old_files_checked": len(before),
                                 "no_response_arrays_decoded": True, "python": platform.python_version(),
                                 "elapsed_seconds": time.perf_counter() - start})
    completion = "# 阶段4.5完成报告\n\n" + intro + table(main_coverage[["split", "targets", "nonisolated", "isolated", "isolated_percent"]]) + "\n\n"
    completion += "**结论：当前主图适合作为保守带符号先验开展受控实验，不适合直接使用仅靠局部扰动标记传播的普通GraphSAGE。必须调整消息传递设计。** 推荐32维、1层正负双通道，加自分支与全局目标条件；最多2层作为后续验证比较，参数解析预算5857–8961，未实现或训练。\n\n"
    completion += f"59.25%孤立来源：表达支持不足12、相关幅度未达阈值1077、稳定筛选失去全部邻居96。104目标中74孤立；四个指定零表达目标信息不足，不能靠GNN恢复。现存K8/K16稳定union不能改善覆盖，暂不替换正式主图。\n\n验收重新统计全部24个现存图变体，核对双图CSR/边表/节点顺序与孤立归因；旧产物 {len(before)} 个文件SHA256前后相同。未打开响应数组。审计脚本可复现，详细结果见validation.json、data-access-audit.json及两个哈希快照。\n\n"
    completion += "报告索引：\n\n" + "\n".join(f"- [{name}]({name})" for name in ["01-target-coverage.md", "02-isolation-sources.md", "03-graph-structure.md", "04-alternative-graphs.md", "05-graphsage-design.md"]) + "\n\n停止在阶段4.5，等待用户检查；没有进入GNN开发。\n"
    (OUT / "06-stage4_5-completion.md").write_text(completion, encoding="utf-8")
    print(json.dumps({"status": "passed", "coverage": main_coverage.to_dict(orient="records"), "legacy_files_unchanged": len(before)}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
