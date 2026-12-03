"""Pre-test gate: no sealed response/expression file may be opened here."""
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch

from stage6B_common import (
    ROOT, OUT, SEALED, PROTOCOL_FILES, read_json, protected_snapshot, model_registry,
    load_model, predict, freeze_report_paths, file_sha256, write_json,
)

from perturbgraph.training.gnn_inputs import load_graphsage_inputs
from perturbgraph.training.graph_fit import state_sha256


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT / "freeze.json").exists() or (OUT / "release-started.json").exists():
        raise FileExistsError("Final freeze/release already exists; it must not be overwritten")
    blocked = []
    def guard(event, args):
        if event == "open" and isinstance(args[0], (str, bytes)):
            value = args[0].decode() if isinstance(args[0], bytes) else args[0]
            if Path(value).name in SEALED:
                blocked.append(value)
                raise PermissionError("Test-freeze audit cannot open sealed archives")
    sys.addaudithook(guard)
    config = read_json(ROOT / "configs/stage6B.json")
    assert config["seeds"] == [17, 29, 43, 71, 101]
    assert config["metrics"] == ["MAE", "RMSE", "Pearson", "Spearman"]
    assert all(config[key] is False for key in ["retraining", "hyperparameter_search", "best_seed_selection", "test_early_stopping"])
    torch.set_num_threads(config["CPU_threads"])
    torch.use_deterministic_algorithms(True)
    assert torch.version.cuda is None
    protected = protected_snapshot()
    inputs = load_graphsage_inputs(ROOT)
    fixed = inputs.targets.set_index("ensembl_id").split.to_dict()
    groups = {split: inputs.targets.loc[inputs.targets.split.eq(split), "ensembl_id"].tolist() for split in ["train", "validation", "test"]}
    assert [len(groups[s]) for s in ["train", "validation", "test"]] == [73, 16, 15]
    assert not any(set(groups[a]) & set(groups[b]) for a, b in [("train", "validation"), ("train", "test"), ("validation", "test")])
    access3 = read_json(ROOT / "reports/stage3/data-access-audit.json")
    access6 = read_json(ROOT / "reports/stage6/data-access-audit.json")
    card = read_json(ROOT / "artifacts/stage3/model-card.json")
    for key, split in [("train_ids", "train"), ("validation_ids", "validation"), ("sealed_test_ids", "test")]:
        assert set(access3[key]) == set(groups[split])
    assert set(access3["numerically_decoded_response_ids"]) == set(groups["train"]) | set(groups["validation"])
    assert access3["test_response_rows_decoded"] == 0 and access3["test_predictions_generated"] is False
    assert set(card["training_ids"]) == set(groups["train"]) and set(card["validation_ids"]) == set(groups["validation"])
    assert card["test_evaluated"] is False and card["gene_ids"] == list(inputs.gene_ids)
    assert set(access6["training_response_rows_used_for_gradients"]) == set(groups["train"])
    assert set(access6["validation_rows_used_for_early_stopping"]) == set(groups["validation"])
    assert access6["test_response_archive_open_calls"] == access6["test_response_rows_decoded"] == access6["test_predictions"] == 0
    assert not access6["validation_tuning"] if "validation_tuning" in access6 else True
    assert read_json(ROOT / "reports/stage6/validation.json")["status"] == "passed"
    source = read_json(ROOT / "artifacts/stage6/code-version.json")
    for relative, digest in source["files"].items():
        assert file_sha256(ROOT / relative) == digest
    locked = read_json(ROOT / "reports/stage6/locked-experiment.json")
    assert locked["code_version"] == source["source_sha256"]
    assert read_json(ROOT / "configs/stage6.json") == locked["config"]
    assert file_sha256(ROOT / "configs/stage6.json") == locked["config_sha256"]
    assert config["seeds"] == locked["config"]["seeds"] and config["graph_modes"] == locked["config"]["graph_modes"]
    scaler = joblib.load(ROOT / "artifacts/stage3/feature-scaler.joblib")
    registry = model_registry(config)
    version_rows = []
    for entry in registry:
        model, view, metadata = load_model(entry, inputs)
        if entry["family"] == "gnn":
            provenance = metadata["provenance"]
            record = read_json(ROOT / entry["training_record"])
            assert metadata["trained"] and metadata["config"] == locked["config"]["model"]
            assert provenance["seed"] == entry["seed"] and provenance["graph_mode"] == entry["graph_mode"]
            assert provenance["training"] == locked["config"]["training"]
            assert provenance["code_version"] == source["source_sha256"] and provenance["feature_names"] == list(inputs.feature_names)
            assert state_sha256(model) == record["best_state_sha256"]
            history = pd.read_csv(ROOT / f"reports/stage6/runs/{entry['run']}/history.tsv", sep="\t")
            assert int(history.loc[history.validation_MAE.idxmin(), "epoch"]) == entry["best_epoch"] == provenance["best_epoch"]
            assert np.isclose(history.validation_MAE.min(), record["metrics"]["MAE"], rtol=0, atol=1e-12)
            for relative, digest in provenance["input_sha256"].items():
                assert Path(relative).name not in SEALED and file_sha256(ROOT / relative) == digest
        with np.load(ROOT / entry["validation_predictions"], allow_pickle=False) as archive:
            ids = archive["target_ids"].tolist()
            assert set(ids) == set(groups["validation"]) and archive["gene_ids"].tolist() == list(inputs.gene_ids)
            expected = archive["prediction"]
        reproduced = predict(model, view, entry, inputs, ids, scaler)
        max_difference = float(abs(reproduced - expected).max())
        if entry["family"] == "gnn":
            np.testing.assert_array_equal(reproduced, expected)
        else:
            np.testing.assert_allclose(reproduced, expected, rtol=0, atol=config["baseline_validation_reproduction_atol"])
        version_rows.append({"run": entry["run"], "model": entry["model"], "seed": entry["seed"],
                             "graph_mode": entry["graph_mode"], "checkpoint": entry["checkpoint"],
                             "checkpoint_sha256": file_sha256(ROOT / entry["checkpoint"]),
                             "best_validation_epoch": entry.get("best_epoch"), "validation_reproduction_max_difference": max_difference,
                             "reported_parameter_count": model.parameter_count})
    assert protected == protected_snapshot() and not blocked
    suites = list(ET.parse(OUT / "protocol-tests.xml").getroot().iter("testsuite"))
    assert all(int(s.attrib.get("failures", 0)) == int(s.attrib.get("errors", 0)) == int(s.attrib.get("skipped", 0)) == 0 for s in suites)
    version_frame = pd.DataFrame(version_rows)
    version_frame.to_csv(OUT / "frozen-model-versions.tsv", sep="\t", index=False)
    nodes = pd.read_csv(ROOT / "data/processed/norman2019-v1/graphs/gene_nodes.tsv", sep="\t")
    target_meta = inputs.targets.merge(nodes[["gene_id", "pearson_degree", "detected_cells"]], left_on="ensembl_id", right_on="gene_id", validate="one_to_one")
    target_meta.loc[target_meta.split.eq("test")].to_csv(OUT / "test-targets.tsv", sep="\t", index=False)
    focus = target_meta.loc[target_meta.target_standard.isin(["FOXF1", "HOXA13", "MAP2K6", "PTPN13"])].copy()
    focus_indices = [inputs.gene_ids.index(gene) for gene in focus.ensembl_id]
    assert len(focus) == 4 and (inputs.raw_features[focus_indices] == 0).all() and focus.pearson_degree.eq(0).all()
    focus.to_csv(OUT / "zero-feature-targets.tsv", sep="\t", index=False)
    protocol_hashes = {relative: file_sha256(ROOT / relative) for relative in PROTOCOL_FILES}
    protocol_hashes["reports/stage6B/protocol-tests.xml"] = file_sha256(OUT / "protocol-tests.xml")
    protocol_hashes["reports/stage6B/frozen-model-versions.tsv"] = file_sha256(OUT / "frozen-model-versions.tsv")
    for name in ["test-targets.tsv", "zero-feature-targets.tsv"]:
        protocol_hashes[f"reports/stage6B/{name}"] = file_sha256(OUT / name)
    expected_response_sha = read_json(ROOT / "reports/stage2/artifact-sha256.json")[config["response_archive"]]
    freeze = {"status": "passed", "test_response_not_opened_in_this_audit": True, "blocked_sealed_open_attempts": len(blocked),
              "protocol": config, "registry": registry, "target_lists": groups, "fixed_splits": fixed,
              "gene_ids": list(inputs.gene_ids), "feature_names": list(inputs.feature_names),
              "zero_feature_node_indices": focus_indices,
              "source_code_version": source["source_sha256"], "expected_response_sha256": expected_response_sha,
              "frozen_file_sha256": {**protected["sha256"], **protocol_hashes},
              "sealed_archive_stats": protected["sealed_archive_stats"],
              "protocol_test_count": sum(int(s.attrib["tests"]) for s in suites),
              "historical_scope": "Stage2 created/checked preprocessing labels. Model development records show no numerical test-row decoding or scoring; stage3 ZIP seeks may decompress skipped bytes and earlier integrity hashing read opaque bytes. Evidence is existing code/artifacts/logs, not proof of all external-system access."}
    path, digest_path = freeze_report_paths()
    write_json(path, freeze)
    digest_path.write_text(file_sha256(path) + "\n", encoding="ascii")
    (OUT / "01-pretest-freeze.md").write_text(
        "# 测试前冻结审计\n\n冻结检查通过，尚未打开本阶段测试响应。固定目标划分73/16/15，19个模型实例（4个既有基线+3模式×5种子）全部保留；模型、配置、特征顺序、2000节点顺序及正式图已核对。\n\n"
        + f"{len(freeze['frozen_file_sha256'])}个文件的SHA256见freeze.json；冻结清单自身SHA256见freeze.json.sha256。19份模型的验证预测重新生成并通过既定一致性检查，图模型逐元素精确重现。模型权重与epoch选择未更改。\n\n"
        + "历史记录显示：训练和验证名单不包含测试目标；阶段6A未打开混合响应归档，阶段3行选择代码未数值解码测试行。阶段2曾生成并验收正式标签，旧完整性检查也曾读取文件字节，不能描述为文件从未被任何代码打开；这里的封存指未用于模型训练、调参或评价。此结论依据可审计的代码和产物，不声称能证明记录范围外的访问。\n\n"
        + "本阶段所有指标、15目标等权宏平均、五种子均值及样本SD、未定义相关处理、孤立分层和禁止事后选种子均在configs/stage6B.json中提前固定。响应归档只核对既有size/mtime；放行后、数值解码前再校验官方阶段2文件SHA256。\n", encoding="utf-8")
    print(f"Freeze passed: {len(registry)} model instances, {len(freeze['frozen_file_sha256'])} frozen hashes, no sealed archive opened.")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        OUT.mkdir(parents=True, exist_ok=True)
        write_json(OUT / "freeze-failure.json", {"status": "failed", "error": str(error), "test_response_access_allowed": False})
        raise
