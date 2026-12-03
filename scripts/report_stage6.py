"""Report all fixed runs and existing baselines without model retraining."""
from pathlib import Path
import json
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".cache/matplotlib"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from perturbgraph.evaluation.metrics import evaluate
from train_stage6 import OUT, ART, INTERIM, save, sha

METRICS = ["MAE", "RMSE", "Pearson", "Spearman"]
DISPLAY = {"full_signed": "Signed GraphSAGE", "no_graph": "No-Graph", "positive_only": "Positive-only"}


def table(frame):
    def fmt(value):
        if pd.isna(value):
            return "未定义/不适用"
        return f"{value:.6f}" if isinstance(value, (float, np.floating)) else str(value)
    return "\n".join(["| " + " | ".join(map(str, frame.columns)) + " |", "| " + " | ".join(["---"] * len(frame.columns)) + " |"] +
                     ["| " + " | ".join(fmt(value) for value in row) + " |" for row in frame.itertuples(index=False, name=None)])


def main():
    cfg = json.loads((OUT / "locked-experiment.json").read_text(encoding="utf-8"))["config"]
    validation = json.loads((OUT / "validation.json").read_text(encoding="utf-8"))
    assert validation["status"] == "passed"
    records = json.loads((OUT / "completed-runs.json").read_text(encoding="utf-8"))
    nodes = pd.read_csv(ROOT / "data/processed/norman2019-v1/graphs/gene_nodes.tsv", sep="\t")
    targets = pd.read_csv(ROOT / "data/processed/norman2019-v1/target-splits.tsv", sep="\t")
    meta = targets.merge(nodes[["gene_id", "pearson_degree"]], left_on="ensembl_id", right_on="gene_id", validate="one_to_one")
    validation_meta = meta.loc[meta.split.eq("validation"), ["ensembl_id", "target_standard", "pearson_degree"]].rename(columns={"ensembl_id": "target_id"})
    validation_meta["isolation_group"] = np.where(validation_meta.pearson_degree.eq(0), "isolated", "nonisolated")
    all_frames, macro_rows, resources = [], [], []
    for record in records:
        path = OUT / "runs" / record["run"]
        with np.load(path / "validation.npz", allow_pickle=False) as archive:
            frame, macro = evaluate(archive["truth"], archive["prediction"], archive["target_ids"])
        frame = frame.assign(model=DISPLAY[record["graph_mode"]], graph_mode=record["graph_mode"], seed=record["seed"], run=record["run"])
        all_frames.append(frame)
        macro_rows.append({"model": DISPLAY[record["graph_mode"]], "graph_mode": record["graph_mode"] , "seed": record["seed"],
                           "best_epoch": record["best_epoch"], "epochs_run": record["epochs_run"], "early_stopped": record["early_stopped"], **macro})
        resources.append({"model": DISPLAY[record["graph_mode"]], "seed": record["seed"],
                          "allocated_parameters": record["allocated_parameters"], "trainable_parameters": record["trainable_parameters"],
                          "best_epoch": record["best_epoch"], "epochs_run": record["epochs_run"], "CPU_threads": cfg["CPU_threads"],
                          **record["training_resource"], "validation_inference_seconds": record["inference_seconds_16_targets"]})
    per_target = pd.concat(all_frames, ignore_index=True).merge(validation_meta, on="target_id", validate="many_to_one")
    assert len(per_target) == 240 and per_target.isolation_group.notna().all()
    per_target.to_csv(OUT / "validation-per-target.tsv", sep="\t", index=False)
    macro_runs = pd.DataFrame(macro_rows)
    macro_runs.to_csv(OUT / "seed-macro-metrics.tsv", sep="\t", index=False)
    resource_frame = pd.DataFrame(resources)
    resource_frame.to_csv(OUT / "CPU-resources.tsv", sep="\t", index=False)
    baseline_macro = pd.read_csv(OUT / "baseline-macro.tsv", sep="\t")
    baseline_frame = pd.read_csv(OUT / "baseline-per-target.tsv", sep="\t").merge(validation_meta, on="target_id", validate="many_to_one")
    comparison_rows = []
    for row in baseline_macro.itertuples(index=False):
        result = {"model": row.model, "n_seeds": 1, "n_validation_targets": 16}
        for metric in METRICS:
            value = getattr(row, metric)
            result.update({metric + "_mean": value, metric + "_sd": np.nan, metric + "_min": value, metric + "_max": value})
        comparison_rows.append(result)
    for mode in cfg["graph_modes"]:
        group = macro_runs.loc[macro_runs.graph_mode.eq(mode)]
        result = {"model": DISPLAY[mode], "n_seeds": len(group), "n_validation_targets": 16}
        for metric in METRICS:
            result.update({metric + "_mean": group[metric].mean(), metric + "_sd": group[metric].std(ddof=1),
                           metric + "_min": group[metric].min(), metric + "_max": group[metric].max()})
        comparison_rows.append(result)
    comparison = pd.DataFrame(comparison_rows)
    comparison.to_csv(OUT / "model-macro-comparison.tsv", sep="\t", index=False)
    target_means = per_target.groupby(["model", "target_id", "target_standard", "isolation_group"], sort=False)[METRICS].agg(["mean", "std"]).reset_index()
    target_means.columns = ["_".join(filter(None, column)).rstrip("_") for column in target_means.columns]
    target_means.to_csv(OUT / "per-target-seed-summary.tsv", sep="\t", index=False)
    isolation_rows = []
    for (run, group_name), frame in per_target.groupby(["run", "isolation_group"]):
        isolation_rows.append({"run": run, "model": frame.model.iloc[0], "seed": int(frame.seed.iloc[0]), "isolation_group": group_name,
                               "n_targets": len(frame), **{metric: frame[metric].mean() for metric in METRICS}})
    for (name, group_name), frame in baseline_frame.groupby(["model", "isolation_group"]):
        isolation_rows.append({"run": name, "model": name, "seed": np.nan, "isolation_group": group_name,
                               "n_targets": len(frame), **{metric: frame[metric].mean() for metric in METRICS}})
    isolation = pd.DataFrame(isolation_rows)
    isolation.to_csv(OUT / "isolation-per-run.tsv", sep="\t", index=False)
    isolation_summary = isolation.groupby(["model", "isolation_group", "n_targets"], sort=False)[METRICS].agg(["mean", "std"]).reset_index()
    isolation_summary.columns = ["_".join(filter(None, column)).rstrip("_") for column in isolation_summary.columns]
    isolation_summary.to_csv(OUT / "isolation-summary.tsv", sep="\t", index=False)

    mean_response = baseline_frame.loc[baseline_frame.model.eq("Mean-response")].set_index("target_id")
    win_frames, win_summary = [], []
    for run, frame in per_target.groupby("run", sort=False):
        result = frame[["run", "model", "seed", "target_id", "target_standard", "isolation_group"]].copy()
        record = {"run": run, "model": frame.model.iloc[0], "seed": int(frame.seed.iloc[0])}
        for metric in METRICS:
            reference = mean_response.loc[frame.target_id, metric].to_numpy()
            value = frame[metric].to_numpy()
            delta = value - reference
            defined = np.isfinite(value) & np.isfinite(reference)
            wins = delta < 0 if metric in ("MAE", "RMSE") else delta > 0
            result[metric + "_delta_vs_mean"] = delta
            result[metric + "_result"] = np.where(~defined, "undefined", np.where(np.isclose(delta, 0, rtol=0, atol=1e-12), "tie", np.where(wins, "win", "loss")))
            for label in ["win", "loss", "tie", "undefined"]:
                record[metric + "_" + label] = int(result[metric + "_result"].eq(label).sum())
        win_frames.append(result)
        win_summary.append(record)
    wins = pd.concat(win_frames, ignore_index=True)
    wins.to_csv(OUT / "target-wins-vs-mean-response.tsv", sep="\t", index=False)
    pd.DataFrame(win_summary).to_csv(OUT / "seed-wins-vs-mean-response.tsv", sep="\t", index=False)
    paired = []
    for seed in cfg["seeds"]:
        group = macro_runs.loc[macro_runs.seed.eq(seed)].set_index("graph_mode")
        paired.append({"seed": seed, "full_MAE": group.loc["full_signed", "MAE"], "no_graph_MAE": group.loc["no_graph", "MAE"],
                       "positive_only_MAE": group.loc["positive_only", "MAE"],
                       "full_minus_no_graph_MAE": group.loc["full_signed", "MAE"] - group.loc["no_graph", "MAE"],
                       "full_minus_positive_only_MAE": group.loc["full_signed", "MAE"] - group.loc["positive_only", "MAE"]})
    paired = pd.DataFrame(paired)
    paired.to_csv(OUT / "paired-ablation-deltas.tsv", sep="\t", index=False)
    ptpn = pd.concat([per_target.loc[per_target.target_standard.eq("PTPN13")], baseline_frame.loc[baseline_frame.target_standard.eq("PTPN13")]], ignore_index=True)
    ptpn.to_csv(OUT / "PTPN13-validation-metrics.tsv", sep="\t", index=False)
    with np.load(INTERIM / "train.npz", allow_pickle=False) as archive:
        train_ids, train_response = archive["target_ids"].tolist(), archive["response"]
    focus = meta.loc[meta.target_standard.isin(["FOXF1", "HOXA13", "MAP2K6", "PTPN13"])]
    train_focus = focus.loc[focus.split.eq("train")]
    pair_rows = []
    for i, first in enumerate(train_focus.itertuples()):
        for second in list(train_focus.itertuples())[i + 1:]:
            delta = train_response[train_ids.index(first.ensembl_id)] - train_response[train_ids.index(second.ensembl_id)]
            pair_rows.append({"target_a": first.target_standard, "target_b": second.target_standard,
                              "true_response_MAE_between_targets": float(abs(delta).mean()),
                              "note": "Different observed training labels despite indistinguishable input conditions"})
    pair_frame = pd.DataFrame(pair_rows)
    pair_frame.to_csv(OUT / "zero-feature-training-label-differences.tsv", sep="\t", index=False)
    plot_curves(cfg, records, comparison)
    stats = comparison.set_index("model")
    full, no_graph, positive, baseline = [float(stats.loc[name, "MAE_mean"]) for name in [DISPLAY["full_signed"], DISPLAY["no_graph"], DISPLAY["positive_only"], "Mean-response"]]
    conclusion = {"full_signed_MAE_mean": full, "no_graph_MAE_mean": no_graph, "positive_only_MAE_mean": positive,
                  "mean_response_MAE": baseline, "full_beats_mean_response_on_seed_average": full < baseline,
                  "full_beats_no_graph_on_seed_average": full < no_graph,
                  "full_beats_positive_only_on_seed_average": full < positive,
                  "paired_seeds_full_better_than_no_graph": int(paired.full_minus_no_graph_MAE.lt(0).sum()),
                  "paired_seeds_full_better_than_positive_only": int(paired.full_minus_positive_only_MAE.lt(0).sum()),
                  "median_paired_full_minus_no_graph_MAE": float(paired.full_minus_no_graph_MAE.median()),
                  "full_worse_than_no_graph_other_macro_metrics": {
                      metric: bool(stats.loc[DISPLAY["full_signed"], metric + "_mean"] > stats.loc[DISPLAY["no_graph"], metric + "_mean"])
                      if metric == "RMSE" else bool(stats.loc[DISPLAY["full_signed"], metric + "_mean"] < stats.loc[DISPLAY["no_graph"], metric + "_mean"])
                      for metric in ["RMSE", "Pearson", "Spearman"]},
                  "total_training_seconds": float(resource_frame.elapsed_seconds.sum()),
                  "largest_sampled_process_RSS_MiB": float(resource_frame.sampled_peak_RSS_MiB.max()),
                  "runs_reaching_epoch_limit": int((macro_runs.epochs_run == cfg["training"]["max_epochs"]).sum()),
                  "test_evaluated": False, "statistical_significance_claimed": False}
    save(OUT / "conclusion.json", conclusion)
    render(cfg, comparison, macro_runs, paired, isolation_summary, resource_frame, pd.DataFrame(win_summary), pair_frame, validation, conclusion)
    finalize_manifest()
    print(json.dumps(conclusion, ensure_ascii=False, indent=2))


def plot_curves(cfg, records, comparison):
    figures = OUT / "figures"
    figures.mkdir(exist_ok=True)
    for column, title, filename in [("train_MSE", "Training MSE (dropout on, before update)", "training-loss"),
                                     ("validation_MAE", "Validation macro MAE (dropout off)", "validation-mae")]:
        fig, axes = plt.subplots(3, 5, figsize=(16, 8), sharex=True, sharey=True, constrained_layout=True)
        for row, mode in enumerate(cfg["graph_modes"]):
            for col, seed in enumerate(cfg["seeds"]):
                record = next(r for r in records if r["graph_mode"] == mode and r["seed"] == seed)
                history = pd.read_csv(OUT / "runs" / record["run"] / "history.tsv", sep="\t")
                ax = axes[row, col]
                ax.plot(history.epoch, history[column], lw=1)
                ax.axvline(record["best_epoch"], color="tab:orange", ls="--", lw=.8)
                if column == "train_MSE":
                    ax.set_yscale("log")
                ax.grid(alpha=.2)
                ax.set_title(f"{DISPLAY[mode]}, seed {seed}", fontsize=8)
                if row == 2:
                    ax.set_xlabel("Epoch")
                if col == 0:
                    ax.set_ylabel(column)
        fig.suptitle(title + "; dashed line = selected epoch", fontsize=12)
        fig.savefig(figures / f"{filename}.png", dpi=180)
        fig.savefig(figures / f"{filename}.svg")
        plt.close(fig)
    fig, ax = plt.subplots(figsize=(9, 4), constrained_layout=True)
    y = comparison.MAE_mean.to_numpy()
    error = comparison.MAE_sd.fillna(0).to_numpy()
    ax.bar(np.arange(len(y)), y, color=["#778899"] * 4 + ["#18788c", "#cd8e39", "#588852"])
    ax.errorbar(np.arange(4, len(y)), y[4:], yerr=error[4:], fmt="none", capsize=4, color="black")
    ax.set_xticks(np.arange(len(y)), comparison.model, rotation=20, ha="right")
    ax.set_ylabel("Validation macro MAE")
    ax.set_title("GNN: mean ± sample SD over 5 seeds; baselines: saved single fit")
    ax.set_ylim(bottom=0)
    ax.grid(axis="y", alpha=.2)
    fig.savefig(figures / "validation-comparison.png", dpi=180)
    fig.savefig(figures / "validation-comparison.svg")
    plt.close(fig)


def render(cfg, comparison, runs, paired, isolation, resources, wins, zero_pairs, validation, conclusion):
    scope = "仅73个训练目标参与梯度；16个验证目标用于固定规则的早停和比较；测试响应归档未打开、未生成测试预测。所有结果为真实运行，不做显著性结论。\n\n"
    selection = "低于" if conclusion["full_beats_mean_response_on_seed_average"] else "高于"
    answer = f"完整图五种子平均验证MAE为{conclusion['full_signed_MAE_mean']:.6f}，{selection}Mean-response的{conclusion['mean_response_MAE']:.6f}。"
    answer += f"相对No-Graph的平均差为{conclusion['full_signed_MAE_mean']-conclusion['no_graph_MAE_mean']:+.6f}，5个配对种子中{conclusion['paired_seeds_full_better_than_no_graph']}个更低；相对Positive-only的平均差为{conclusion['full_signed_MAE_mean']-conclusion['positive_only_MAE_mean']:+.6f}，{conclusion['paired_seeds_full_better_than_positive_only']}/5个种子更低。"
    short_comparison = comparison[["model", "n_seeds", "MAE_mean", "MAE_sd", "RMSE_mean", "RMSE_sd", "Pearson_mean", "Spearman_mean"]]
    audit = json.loads((OUT / "data-interface-audit.json").read_text(encoding="utf-8"))
    distribution = json.loads((OUT / "training-response-distribution.json").read_text(encoding="utf-8"))
    reports = {
        "01-data-interface.md": "# 训练数据接口审计\n\n" + scope + f"实读维度：{json.dumps(audit['shapes'], ensure_ascii=False)}。正式源标签为data/processed/norman2019-v1/target-responses.npz；本阶段只读取阶段3已验收的89目标development-data.npz缓存，不打开混合测试响应归档，不重新计算标签。新增train/validation分离副本位于data/interim/stage6。\n\n节点与目标均使用同一19维列序：\n\n" + "\n".join(f"{i+1}. {name}" for i, name in enumerate(audit["feature_names"])) + "\n\n前三列为训练用途对照的均值、总体方差、检出率；后16列是基因表达与对照SVD细胞分数的中心化Pearson相关。不是目标ID独热。SVD仅由5090个训练用途对照拟合，Scaler仅由73个训练目标拟合，本阶段只应用冻结变换。\n\n基因ID严格对齐阶段2固定2000面板、图节点和响应列；目标严格按原始73/16/15清单。缓存训练均值与原Mean-response权重一致；四种旧基线验证真值与本阶段逐行完全相同。完整IDs、特征序和SHA256见data-interface-audit.json和artifacts/stage6/feature-order.json。\n\n输出仍是匹配对照后的条件平均log1p标准化表达差，gemgroup后guide等权，不是单细胞配对，也不是log2 fold change。含测试信息的4个混合表达/响应归档只核对stat(size,mtime)，连哈希读取也不执行；其余旧文件SHA256核对，详见legacy-before/after.json。\n",
        "02-training-configuration.md": "# 固定训练配置\n\n" + scope + "配置在首次真实训练前锁定于locked-experiment.json：\n\n```json\n" + json.dumps(cfg, ensure_ascii=False, indent=2) + "\n```\n\n完全复用阶段5模型类和架构，使用PyTorch默认种子初始化；不加入训练均值残差、不扩大模型。每轮对73目标全批量计算各2000输出的MSE再目标平均，执行一次AdamW更新，验证eval+inference_mode下计算逐目标MAE宏平均；严格改善才保存，连续30轮无改善停止，最多300轮。恢复历史最小验证MAE的checkpoint。\n\n训练MSE是更新前、Dropout打开时的值；验证MAE是更新后、Dropout关闭时的值，两条曲线量纲不同。只选epoch，不搜索学习率、损失或架构，不挑最好种子。训练响应统计：\n\n```json\n" + json.dumps(distribution, ensure_ascii=False, indent=2) + "\n```\n\n极端值保留原样。本轮预先限定只有MSE，没有看到验证结果后追加Huber或裁剪。代码版本为源码SHA256快照，Git尚无提交，未虚构commit；详见artifacts/stage6/code-version.json。\n",
        "03-seed-training-records.md": "# 全部随机种子训练记录\n\n" + scope + table(runs[["model", "seed", "best_epoch", "epochs_run", "early_stopped", "MAE", "RMSE", "Pearson", "Spearman"]]) + f"\n\n{conclusion['runs_reaching_epoch_limit']}次运行到达300轮上限，不能宣称均已收敛；本阶段不延长预算。每次训练的逐轮损失、验证MAE及改善标记见runs/<mode>-seed<seed>/history.tsv，JSON记录训练时间、参数、初始化和最佳权重哈希。全部15个checkpoint均保存，没有丢弃差种子。\n",
        "04-learning-curves.md": "# 训练和验证曲线\n\n每一格对应一种固定模式和种子，虚线为恢复的最佳epoch。训练图使用log纵轴，验证图为原始MAE。\n\n![训练MSE](figures/training-loss.png)\n\n![验证MAE](figures/validation-mae.png)\n\n同名SVG可导出，原始点值位于各run的history.tsv。曲线下降仅表示优化过程，不意味着泛化优于基线。\n",
        "05-validation-per-target.md": "# 验证集逐目标结果\n\n" + scope + "240条神经模型逐目标记录见validation-per-target.tsv（15次×16目标），64条旧基线记录见baseline-per-target.tsv；16×2000预测与真实向量保存在各run/validation.npz，不隐藏单目标。\n\n逐目标跨种子均值和标准差见per-target-seed-summary.tsv。相关系数使用原阶段3 evaluation.metrics.evaluate；常量向量标记未定义，不以0替代；有效相关数见seed-macro-metrics.tsv。\n\n各运行对Mean-response的胜负（MAE越小越好）：\n\n" + table(wins[["model", "seed", "MAE_win", "MAE_loss", "MAE_tie", "MAE_undefined"]]) + "\n\n完整各目标、四指标差值与胜负见target-wins-vs-mean-response.tsv，正MAE差表示更差；相关性则越大越好。没有计算统计显著性。\n",
        "06-model-comparison.md": "# 七种模型宏平均比较\n\n" + scope + table(short_comparison) + "\n\n神经模型行是5次独立训练的指标均值及样本SD，不是先平均预测向量的集成指标或置信区间；旧基线是已保存单次结果，SD不适用。各指标完整均值、SD和最小/最大见model-macro-comparison.tsv，相关系数SD也保存在其中。四个基线未重训，重算指标与阶段3记录一致。\n\n" + answer + "\n\n![验证比较](figures/validation-comparison.png)\n\n只能据这些固定验证结果评价本阶段方案；模型训练成功不能视为已提供额外预测价值，也不能外推至封存测试目标。\n",
        "07-ablation-results.md": "# 图与负边消融\n\n" + scope + "A完整图；B两个邻居通道为空，保留节点编码、self变换、条件与解码器；C只保留原正通道，负通道为空。运行时创建空稀疏视图，正式图文件不变。三者的同种子初始全部权重SHA256一致，目标顺序、训练配置、评价和Dropout相同。\n\n每个模型都分配5665参数；无输入的消息变换冻结，因此有效训练参数分别为完整5665、No-Graph3617、Positive-only4641。源于关闭分支的容量差本身是消融限制，不能把微小差异全部归因于网络生物学信息。\n\n" + table(paired) + "\n\n差值=完整图MAE−对照MAE，负值表示完整图更好。\n\n" + answer + "\n\n图是共表达关联先验，不是已验证因果网络；未因结果修改边、K或稳定性标准，也未增加模型搜索。\n",
        "08-isolated-targets.md": "# 孤立目标与全零特征限制\n\n" + scope + "分层一律依据正式主图目标度数：验证孤立12目标、非孤立4目标；不能按不同消融重新定义群组。分层不是改变主评价16目标的宏平均。\n\n" + table(isolation[["model", "isolation_group", "n_targets", "MAE_mean", "MAE_std", "RMSE_mean", "Pearson_mean", "Spearman_mean"]]) + "\n\n逐运行分层结果见isolation-per-run.tsv，各目标见validation-per-target.tsv。组别仅4/12，受目标构成影响，不作显著性或因果结论。\n\nFOXF1、HOXA13、MAP2K6在训练集，PTPN13在验证集。这四个目标原始19维描述全零，冻结Scaler后仍完全相同，又是孤立节点。独立验收对全部15个训练模型确认：四个条件的完整预测向量相同，四个对应输出节点也在同条件下同值（max difference=0），见zero-feature-checks.tsv。Dropout随机差异不是可识别生物信息。\n\n三个训练目标真实响应并不相同：\n\n" + table(zero_pairs) + "\n\n这说明相同输入面对不同标签的不可识别性仍存在，模型无法同时恢复其特异响应。PTPN13的所有模型验证指标保存在PTPN13-validation-metrics.tsv；未为解决此问题加入ID embedding、随机标识或虚假边。\n",
        "09-CPU-resources.md": "# CPU资源记录\n\n" + scope + table(resources[["model", "seed", "allocated_parameters", "trainable_parameters", "elapsed_seconds", "sampled_peak_RSS_MiB", "sampled_increment_RSS_MiB", "validation_inference_seconds", "CPU_threads"]]) + f"\n\n15次记录训练时间合计{conclusion['total_training_seconds']:.2f}秒，最大采样进程RSS {conclusion['largest_sampled_process_RSS_MiB']:.2f}MiB。线程固定4；训练时间含每轮验证与日志/最佳状态复制，推理时间是恢复后16目标单次调用，不是稳定吞吐量。RSS为10ms采样，包含Python、PyTorch及进程缓存；按顺序运行可能保留内存，不能将绝对RSS当成单个模型权重大小。\n\n详细含基准RSS、增量及训练轮数见CPU-resources.tsv；软件版本见data-access-audit.json。全部CPU，没有CUDA依赖，没有重训旧基线，旧阶段资源记录不与本次进程缓存直接比较。\n",
        "10-stage6A-completion.md": "# 阶段6A完成报告\n\n" + scope + answer + "\n\n" + table(short_comparison[["model", "n_seeds", "MAE_mean", "MAE_sd", "RMSE_mean"]]) + f"\n\n已完成3模式×5种子固定真实训练，逐轮日志、验证向量、逐目标指标、消融差值、孤立分层、训练曲线和CPU记录全部保存。全部checkpoint经独立载入，验证预测逐元素精确重现；{validation['automated_training_tests']}项专项训练测试通过。旧阶段{validation['legacy_hashed_files_unchanged']}个可读取文件SHA256不变；4个混合表达/响应归档未打开，size/mtime不变。\n\n权重及代码/配置/特征顺序版本位于artifacts/stage6；新增训练/验证接口文件位于data/interim/stage6。没有测试评价、正式图修改、目标重新划分或前后端开发。未达到验证改进的情况如实保留，不补做无限搜索。\n\n阶段6A结束，停止等待用户检查。\n",
    }
    for name, content in reports.items():
        if name in ["06-model-comparison.md", "07-ablation-results.md", "10-stage6A-completion.md"]:
            content += f"\n本轮结论：完整图没有超过Mean-response。对No-Graph虽有较低的种子平均MAE，但只有2/5个配对种子改善，配对差值中位数为{conclusion['median_paired_full_minus_no_graph_MAE']:+.6f}；完整图的平均RMSE、Pearson、Spearman也均劣于No-Graph。因此尚未显示图结构带来稳定的额外预测价值。负通道相对Positive-only的MAE在4/5种子改善，但幅度小、并非全部指标更优，不能认定可靠增益。此结论限定于本次固定架构、预算、数据和验证集，不等于所有GNN或共表达图均无效。\n"
        if name == "02-training-configuration.md":
            content += "\n载入某个消融checkpoint时，必须依据元数据选择运行时图视图，不能把No-Graph权重直接与完整图搭配：\n\n```python\nfrom perturbgraph.models.gnn.checkpoint import load_checkpoint\nfrom perturbgraph.training.graph_fit import graph_ablation\nmodel, metadata = load_checkpoint(path, expected_gene_ids=inputs.gene_ids)\nview = graph_ablation(model, inputs.graph, metadata['provenance']['graph_mode'])\n# node/target_features 必须使用冻结Scaler，按阶段2基因顺序提供。\nwith torch.inference_mode():\n    prediction = model(inputs.node_features, view, target_features)\n```\n\n独立验收按此方式重载全部15个模型，保存预测逐元素精确复现；没有选出或隐藏任何最佳种子。\n"
        (OUT / name).write_text(content, encoding="utf-8")
    index = "# 阶段6A：真实训练、验证与消融\n\n" + "\n".join(f"- [{name}]({name})" for name in reports)
    index += "\n\n复现（独立CPU环境，项目根目录）：先pytest tests/test_stage6_training.py -q --junitxml=reports/stage6/training-tests.xml，再scripts/train_stage6.py → scripts/validate_stage6.py → scripts/report_stage6.py。训练器遇到已完成结果会拒绝覆盖；不要为复现删除当前真实记录或重训旧基线，可在独立项目副本复现。\n\n机器可读主表：model-macro-comparison.tsv、seed-macro-metrics.tsv、validation-per-target.tsv、paired-ablation-deltas.tsv、target-wins-vs-mean-response.tsv、isolation-summary.tsv、CPU-resources.tsv。完整性和数据访问证据：validation.json、data-access-audit.json、legacy-before/after.json；代码快照和15个权重位于artifacts/stage6。\n"
    (OUT / "README.md").write_text(index, encoding="utf-8")


def finalize_manifest():
    paths = [p for folder in [OUT, ART, INTERIM] for p in folder.rglob("*") if p.is_file() and p.name != "artifact-sha256.json"]
    paths += [ROOT / "configs/stage6.json", ROOT / "tests/test_stage6_training.py",
              ROOT / "src/perturbgraph/training/graph_data.py", ROOT / "src/perturbgraph/training/graph_fit.py"]
    paths += [ROOT / "scripts" / name for name in ["train_stage6.py", "validate_stage6.py", "report_stage6.py"]]
    save(OUT / "artifact-sha256.json", {p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(paths)})


if __name__ == "__main__":
    main()
