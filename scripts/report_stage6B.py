"""Fixed descriptive final-test reports, using saved predictions and truth only."""
import numpy as np
import pandas as pd

from stage6B_common import ROOT, OUT, DISPLAY, read_json, model_names, file_sha256, write_json
from perturbgraph.evaluation.holdout import METRICS, summarize_seeds


def table(frame):
    def fmt(value):
        if pd.isna(value):
            return "未定义/不适用"
        return f"{value:.6f}" if isinstance(value, (float, np.floating)) else str(value)
    return "\n".join(["| " + " | ".join(frame.columns) + " |", "| " + " | ".join(["---"] * len(frame.columns)) + " |"] +
                     ["| " + " | ".join(fmt(value) for value in row) + " |" for row in frame.itertuples(index=False, name=None)])


def build_tables():
    freeze = read_json(OUT / "freeze.json")
    config = freeze["protocol"]
    if read_json(OUT / "test-use-status.json")["status"] != "retired_from_model_development":
        raise ValueError("Final-test evaluation has not completed")
    raw = pd.read_csv(OUT / "test-per-target.tsv", sep="\t")
    runs = pd.read_csv(OUT / "test-run-macro.tsv", sep="\t")
    summary = summarize_seeds(runs, model_names(config))
    summary.to_csv(OUT / "seven-model-test-comparison.tsv", sep="\t", index=False)
    meta = pd.read_csv(OUT / "test-targets.tsv", sep="\t")
    meta = meta[["ensembl_id", "target_standard", "pearson_degree", "detected_cells"]].rename(columns={"ensembl_id": "target_id"})
    meta["isolation_group"] = np.where(meta.pearson_degree.eq(0), "isolated", "nonisolated")
    annotated = raw.merge(meta, on="target_id", validate="many_to_one")
    if len(annotated) != 285 or annotated.isolation_group.isna().any():
        raise ValueError("Final-test target annotations do not cover all predictions")
    annotated.to_csv(OUT / "test-per-target-annotated.tsv", sep="\t", index=False)
    grouped = annotated.groupby(["model", "target_id", "target_standard", "isolation_group"], sort=False)[METRICS].agg(["mean", "std", "count"]).reset_index()
    grouped.columns = ["_".join(filter(None, value)) for value in grouped.columns]
    grouped.to_csv(OUT / "target-seed-summary.tsv", sep="\t", index=False)
    isolation_rows = []
    for (run, isolation_group), frame in annotated.groupby(["run", "isolation_group"], sort=False):
        isolation_rows.append({"run": run, "model": frame.model.iloc[0], "seed": int(frame.seed.iloc[0]),
                               "isolation_group": isolation_group, "n_targets": len(frame),
                               **{metric: frame[metric].mean() for metric in METRICS},
                               "n_defined_Pearson": int(frame.Pearson.notna().sum()), "n_defined_Spearman": int(frame.Spearman.notna().sum())})
    isolation = pd.DataFrame(isolation_rows)
    isolation.to_csv(OUT / "isolation-per-run.tsv", sep="\t", index=False)
    iso_summary = isolation.groupby(["model", "isolation_group", "n_targets"], sort=False)[METRICS].agg(["mean", "std"]).reset_index()
    iso_summary.columns = ["_".join(filter(None, value)) for value in iso_summary.columns]
    iso_summary.to_csv(OUT / "isolation-summary.tsv", sep="\t", index=False)
    mean = annotated.loc[annotated.model.eq("Mean-response")].set_index("target_id")
    wins, win_summary = [], []
    for run, frame in annotated.groupby("run", sort=False):
        if frame.model.iloc[0] == "Mean-response":
            continue
        result = frame[["run", "model", "seed", "target_id", "target_standard", "isolation_group"]].copy()
        record = {"run": run, "model": frame.model.iloc[0], "seed": int(frame.seed.iloc[0])}
        for metric in METRICS:
            delta = frame[metric].to_numpy() - mean.loc[frame.target_id, metric].to_numpy()
            defined = np.isfinite(delta)
            better = delta < 0 if metric in ("MAE", "RMSE") else delta > 0
            result[metric + "_delta_vs_mean"] = delta
            result[metric + "_result"] = np.where(~defined, "undefined", np.where(np.isclose(delta, 0, rtol=0, atol=1e-12), "tie", np.where(better, "win", "loss")))
            for label in ["win", "loss", "tie", "undefined"]:
                record[metric + "_" + label] = int(result[metric + "_result"].eq(label).sum())
        wins.append(result)
        win_summary.append(record)
    pd.concat(wins, ignore_index=True).to_csv(OUT / "target-comparison-vs-mean.tsv", sep="\t", index=False)
    win_summary = pd.DataFrame(win_summary)
    win_summary.to_csv(OUT / "run-wins-vs-mean.tsv", sep="\t", index=False)
    paired = []
    for seed in config["seeds"]:
        row = {"seed": seed}
        frame = runs.loc[runs.seed.eq(seed)].set_index("model")
        for metric in METRICS:
            full = frame.loc[DISPLAY["full_signed"], metric]
            row["full_minus_no_graph_" + metric] = full - frame.loc[DISPLAY["no_graph"], metric]
            row["full_minus_positive_only_" + metric] = full - frame.loc[DISPLAY["positive_only"], metric]
        paired.append(row)
    paired = pd.DataFrame(paired)
    paired.to_csv(OUT / "paired-test-ablation-deltas.tsv", sep="\t", index=False)
    validation_baselines = pd.read_csv(ROOT / "reports/stage3/validation-comparison.tsv", sep="\t").set_index("model")
    validation_neural = {r["run"]: r for r in read_json(ROOT / "reports/stage6/completed-runs.json")}
    difference_rows = []
    for row in runs.itertuples():
        prior = validation_baselines.loc[row.model] if row.model in config["baselines"] else validation_neural[row.run]["metrics"]
        result = {"run": row.run, "model": row.model, "seed": row.seed, "n_validation_targets": 16, "n_test_targets": 15}
        for metric in METRICS:
            result[metric + "_validation"] = prior[metric]
            result[metric + "_test"] = getattr(row, metric)
            result[metric + "_test_minus_validation"] = getattr(row, metric) - prior[metric] if prior[metric] is not None else np.nan
        difference_rows.append(result)
    differences = pd.DataFrame(difference_rows)
    differences.to_csv(OUT / "validation-test-per-run.tsv", sep="\t", index=False)
    diff_summary = differences.groupby("model", sort=False)[[metric + suffix for metric in METRICS for suffix in ["_validation", "_test", "_test_minus_validation"]]].mean().reset_index()
    diff_summary.to_csv(OUT / "validation-test-summary.tsv", sep="\t", index=False)
    full = summary.set_index("model").loc[DISPLAY["full_signed"]]
    reference = summary.set_index("model").loc["Mean-response"]
    model_checks = read_json(OUT / "predictions-before-release.json")["predictions"]
    result = {"full_signed_test_MAE_mean": float(full.MAE_mean), "mean_response_test_MAE": float(reference.MAE_mean),
              "full_signed_beats_mean_response_on_seed_mean_MAE": bool(full.MAE_mean < reference.MAE_mean),
              "full_seeds_beating_mean_response_MAE": int((runs.loc[runs.model.eq(DISPLAY['full_signed']), "MAE"] < reference.MAE_mean).sum()),
              "full_seeds_beating_no_graph_MAE": int(paired.full_minus_no_graph_MAE.lt(0).sum()),
              "full_seeds_beating_positive_only_MAE": int(paired.full_minus_positive_only_MAE.lt(0).sum()),
              "full_minus_no_graph_MAE_mean": float(paired.full_minus_no_graph_MAE.mean()),
              "full_minus_no_graph_MAE_median": float(paired.full_minus_no_graph_MAE.median()),
              "full_minus_positive_only_MAE_mean": float(paired.full_minus_positive_only_MAE.mean()),
              "test_isolated_targets": int(meta.isolation_group.eq("isolated").sum()),
              "test_nonisolated_targets": int(meta.isolation_group.eq("nonisolated").sum()),
              "zero_feature_targets_present_in_test": 0,
              "all_frozen_GNNs_identical_on_four_zero_output_nodes": all(r["four_zero_output_nodes_max_difference"] == 0 for r in model_checks if r["family"] == "gnn"),
              "no_retraining_tuning_or_best_seed_selection": True, "test_set_retired": True}
    focus = pd.read_csv(OUT / "zero-feature-targets.tsv", sep="\t")
    result["zero_feature_targets_present_in_test"] = int(focus.split.eq("test").sum())
    write_json(OUT / "final-conclusions.json", result)
    return freeze, summary, runs, annotated, iso_summary, paired, differences, diff_summary, win_summary, result


def render(tables):
    freeze, summary, runs, annotated, isolation, paired, differences, diff_summary, wins, result = tables
    version = pd.read_csv(OUT / "frozen-model-versions.tsv", sep="\t")
    resources = pd.read_csv(OUT / "test-resources.tsv", sep="\t")
    target_summary = pd.read_csv(OUT / "target-seed-summary.tsv", sep="\t")
    full_target_summary = target_summary.loc[target_summary.model.eq(DISPLAY["full_signed"])]
    config = freeze["protocol"]
    scope = "本报告只评价预先冻结的19个模型实例：4个基线、3架构×5种子。15个测试目标等权，2000基因顺序固定；没有训练、调参、早停或选择最佳测试种子。\n\n"
    short = summary[["model", "n_runs", "MAE_mean", "MAE_sd", "RMSE_mean", "Pearson_mean", "Spearman_mean"]]
    outcome = "低于" if result["full_signed_beats_mean_response_on_seed_mean_MAE"] else "不低于"
    answer = f"Full Signed GraphSAGE五种子平均测试MAE={result['full_signed_test_MAE_mean']:.6f}，{outcome}Mean-response的{result['mean_response_test_MAE']:.6f}；{result['full_seeds_beating_mean_response_MAE']}/5个种子MAE优于Mean-response。"
    answer += f"相对No-Graph的配对MAE平均差={result['full_minus_no_graph_MAE_mean']:+.6f}，{result['full_seeds_beating_no_graph_MAE']}/5种子改善；相对Positive-only平均差={result['full_minus_positive_only_MAE_mean']:+.6f}，{result['full_seeds_beating_positive_only_MAE']}/5种子改善。"
    reports = {
        "02-model-versions.md": "# 模型版本与权重核验\n\n" + scope + table(version[["run", "seed", "checkpoint_sha256", "best_validation_epoch", "validation_reproduction_max_difference"]]) + "\n\n完整文件路径和参数口径见frozen-model-versions.tsv。全部权重在开封前与阶段3/6A manifest校验，验证预测重新生成；图模型逐元素精确一致。基线沿用已保存的模型，MLP的选择规则来自阶段3，图模型来自阶段6A验证MAE；没有在测试上统一重选epoch。\n\n模型、基因面板、图和Scaler的版本以freeze.json中的完整SHA256映射为准，图模型训练源码版本为" + freeze["source_code_version"] + "。阶段6A全部训练日志和归档源码已核对，未修改。基线Mean-response的2000项是冻结训练统计量；不能与GNN可训练参数量混淆。\n",
        "03-test-predictions.md": "# 测试集预测向量\n\n" + scope + "predictions/下共19个NPZ，每个含prediction[15,2000]、target_ids[15]、gene_ids[2000]，总计285条目标级预测向量。完整目录、dtype、形状、SHA256见predictions-before-release.json。所有向量在首次打开测试响应之前已经保存及校验。\n\n真实标签仅从阶段2 target-responses.npz的delta.npy选取固定15行，存为test-truth.npz。数值解码次数1（15行），不重新计算响应或配对细胞。压缩归档完整性哈希与ZIP的字节解压不同于数值解码，细节见test-access-audit.json。标签单位是匹配对照后的平均log1p标准化表达变化，不是UMI差或log2 fold change。\n\n01报告、freeze.json及其独立SHA256均在开封前保存。测试状态见test-use-status.json，已退休，不得参与后续模型开发或调参。\n",
        "04-test-per-target.md": "# 测试集逐目标指标\n\n" + scope + "test-per-target.tsv保存285条逐模型实例、逐目标的MAE、RMSE、Pearson、Spearman和相关性状态；test-per-target-annotated.tsv附加基因符号、主图度数、检出数、孤立类别。target-seed-summary.tsv按架构和目标汇总五种子指标均值、样本SD与有效数量；基线只有单个冻结实例。\n\nFull模型各目标的跨种子汇总：\n\n" + table(full_target_summary[["target_standard", "isolation_group", "MAE_mean", "MAE_std", "RMSE_mean", "Pearson_mean", "Spearman_mean"]]) + "\n\n对Mean-response的逐目标四指标差值和胜负保存在target-comparison-vs-mean.tsv；每次运行胜负见run-wins-vs-mean.tsv。误差越低越好，相关越高越好；未定义相关单独标记，不当作0。\n",
        "05-seven-model-comparison.md": "# 七种模型的最终宏平均\n\n" + scope + table(short) + "\n\n神经网络行是五个固定种子的宏指标均值；SD为样本标准差ddof=1。不是先平均预测的集成指标，也不是置信区间或生物重复变异。基线SD不适用。完整四指标的SD、范围和有效运行数量见seven-model-test-comparison.tsv；每次运行的有效相关目标数量见test-run-macro.tsv。\n\n" + answer + "\n\n这些是当前冻结方案的最终描述性结果，不能因单个种子优秀而宣称有效。没有统计显著性检验，不根据测试排名反向选择模型或更改开发结论。\n",
        "06-five-seed-results.md": "# 全部随机种子与消融\n\n" + scope + table(runs.loc[runs.model.isin(DISPLAY.values()), ["model", "seed", "MAE", "RMSE", "Pearson", "Spearman"]]) + "\n\n全部五种子均保留，与阶段6A一一对应；checkpoint只按原验证MAE选择。\n\n配对种子消融（差值为Full减对照；误差负值更好，相关正值更好）：\n\n" + table(paired) + "\n\n各架构使用同一训练/验证/测试清单、19维特征、标准化器和评价函数。Full保留正负边、No-Graph禁用两个邻居通道、Positive-only禁用负通道，均复用冻结阶段6A权重。分支有效容量不同，不能将所有差异单独归为图信息；更不能把负相关解释为真实抑制关系。\n",
        "07-isolated-targets.md": "# 孤立目标与四个全零特征基因\n\n" + scope + f"按正式Pearson图定义，测试目标孤立{result['test_isolated_targets']}、非孤立{result['test_nonisolated_targets']}；各架构采用同一分组，不按消融后的空图重分。\n\n" + table(isolation[["model", "isolation_group", "n_targets", "MAE_mean", "MAE_std", "RMSE_mean", "Pearson_mean", "Spearman_mean"]]) + "\n\n逐运行分组结果及有效相关数见isolation-per-run.tsv。两组目标构成不同，样本仅10/5，不作组间因果或显著性推断。\n\nFOXF1、HOXA13、MAP2K6属于训练目标，PTPN13属于验证目标，四者均不属于本次15个测试目标。因此不能把它们此前的验证表现称为本次目标泛化测试结果。原始19维控制特征全零且均孤立，标准化后仍相同；条件不可区分的结论来自冻结模型结构和阶段6A既有验收。\n\n这四个基因仍在2000维输出中，全部15个图模型对它们在同一测试条件下的预测完全相同；精确差值见predictions-before-release.json。全局条件解决信息到达问题，不能凭空补足这些基因的生物信息。未加入ID embedding或虚假边。\n",
        "08-validation-test-differences.md": "# 验证与测试性能变化\n\n" + scope + table(diff_summary[["model", "MAE_validation", "MAE_test", "MAE_test_minus_validation", "RMSE_validation", "RMSE_test", "Pearson_validation", "Pearson_test", "Spearman_validation", "Spearman_test"]]) + "\n\n逐种子、四指标的差值见validation-test-per-run.tsv；这里按各次运行对照其已有验证指标，不重选checkpoint、不重新生成训练标签。\n\n验证16个目标、测试15个目标并非同一批对象；孤立比例分别12/16与10/15，目标构成、响应规模及对照用途也不同。误差变小或变大不能直接归为分布漂移或泛化机制，更不能据此启动新一轮对该测试集的优化。\n",
        "09-test-resources.md": "# 测试CPU资源\n\n" + scope + table(resources[["run", "seed", "load_seconds", "prediction_seconds_15_targets", "sampled_peak_RSS_MiB", "sampled_increment_RSS_MiB", "CPU_threads"]]) + "\n\n资源仅为每个冻结实例一次15目标批量推理，不是预热后的吞吐基准。模型加载和推理分开计时，RSS按10ms采样并包含Python/PyTorch及进程缓存，短调用可能漏采瞬时峰值；不能当作模型独占权重内存。标签解码耗时及Python/NumPy/PyTorch版本见test-access-audit.json。全部CPU，没有任何优化器步骤、参数更新或预处理器拟合。\n",
        "10-stage6B-completion.md": "# 阶段6B完成报告\n\n" + scope + answer + "\n\n" + table(short) + "\n\n已保存全部19份预测矩阵、共享15×2000真值、285条逐目标指标、五种子波动、图消融、孤立分层、验证/测试差异、资源和版本证据。权重和配置保持冻结，没有根据测试结果挑种子、调参数或重训。\n\n四个全零特征目标均不在此次测试目标列表中，其不可区分限制仍存在；不能以本次结果声称解决了该问题。图仍是共表达关联图，不是已验证因果调控网络。\n\n测试集已永久退出模型开发与调参，只允许对本次冻结预测和指标做只读复核。阶段6B结束，停止。\n",
    }
    for name, content in reports.items():
        (OUT / name).write_text(content, encoding="utf-8")
    index = "# 阶段6B：冻结模型的最终测试\n\n- [01-pretest-freeze.md](01-pretest-freeze.md)\n" + "\n".join(f"- [{name}]({name})" for name in reports)
    index += "\n\n冻结证据：freeze.json、freeze.json.sha256、frozen-model-versions.tsv。所有19份预测在开封前保存，见predictions-before-release.json；最终标签一次选行解码，见test-access-audit.json。test-use-status.json表示测试集已退出开发。\n\n不得再次运行evaluate_stage6B.py。只读复核执行python scripts/verify_stage6B.py；该脚本使用已保存的真值/预测，不打开原始响应归档、不重新预测或选择模型。报告可从冻结结果重新生成，不能将其用于下一轮开发。\n"
    (OUT / "README.md").write_text(index, encoding="utf-8")
    docs = ROOT / "docs/TEST_SET_RETIRED.md"
    docs.write_text("# PerturbGraph测试集已退出开发\n\n阶段6B已完成唯一正式最终评价。固定15目标清单见reports/stage6B/freeze.json。任何后续模型开发、特征或图选择、超参数优化、早停与最佳种子选择均不得使用这些测试响应或本次测试指标。\n\n保留所有原始模型和本次预测，只允许核对同一冻结结果；若将来继续研究，应另行设计独立未使用的评价数据，而不能将当前测试集重新称为未见测试集。封存标记是项目工作流约束，不是操作系统访问控制。\n", encoding="utf-8")


def finalize_manifest():
    paths = [p for p in OUT.rglob("*") if p.is_file() and p.name != "artifact-sha256.json"]
    paths += [ROOT / "docs/TEST_SET_RETIRED.md"]
    write_json(OUT / "artifact-sha256.json", {p.relative_to(ROOT).as_posix(): file_sha256(p) for p in sorted(paths)})


def main():
    tables = build_tables()
    render(tables)
    finalize_manifest()
    print(table(tables[1][["model", "n_runs", "MAE_mean", "MAE_sd", "RMSE_mean", "Pearson_mean", "Spearman_mean"]]))


if __name__ == "__main__":
    main()
