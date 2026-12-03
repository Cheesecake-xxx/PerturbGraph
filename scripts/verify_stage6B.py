"""Verify the same saved final results; never reopen source test labels or infer."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from stage6B_common import ROOT, OUT, SEALED, read_json, protected_snapshot, model_names
from perturbgraph.evaluation.holdout import METRICS, assert_frozen_files, file_sha256, summarize_seeds, write_json
from perturbgraph.evaluation.metrics import evaluate


def main():
    blocked = []
    def guard(event, args):
        if event == "open" and isinstance(args[0], (str, bytes)):
            value = args[0].decode() if isinstance(args[0], bytes) else args[0]
            if Path(value).name in SEALED:
                blocked.append(value)
                raise PermissionError("Verification only uses saved final results, not source labels")
    sys.addaudithook(guard)
    freeze = read_json(OUT / "freeze.json")
    freeze_hash = file_sha256(OUT / "freeze.json")
    assert freeze_hash == (OUT / "freeze.json.sha256").read_text(encoding="ascii").strip()
    assert_frozen_files(ROOT, freeze["frozen_file_sha256"])
    assert protected_snapshot()["sealed_archive_stats"] == freeze["sealed_archive_stats"]
    release = read_json(OUT / "release-started.json")
    status = read_json(OUT / "test-use-status.json")
    access = read_json(OUT / "test-access-audit.json")
    prediction_manifest = read_json(OUT / "predictions-before-release.json")
    assert release["freeze_sha256"] == status["freeze_sha256"] == access["freeze_sha256"] == prediction_manifest["freeze_sha256"] == freeze_hash
    assert status["formal_test_release_count"] == 1 and status["status"] == "retired_from_model_development"
    assert prediction_manifest["test_response_opened"] is False and access["all_predictions_written_before_response_access"]
    assert access["delta_member_open_count"] == 1 and access["numerical_rows_decoded"] == 15
    assert access["response_archive_sha256"] == freeze["expected_response_sha256"]
    assert file_sha256(OUT / "test-truth.npz") == status["truth_sha256"] == access["truth_copy_sha256"]
    with np.load(OUT / "test-truth.npz", allow_pickle=False) as archive:
        truth = archive["truth"]
        assert archive["target_ids"].tolist() == freeze["target_lists"]["test"]
        assert archive["gene_ids"].tolist() == freeze["gene_ids"]
    assert truth.shape == (15, 2000) and np.isfinite(truth).all()
    saved_targets = pd.read_csv(OUT / "test-per-target.tsv", sep="\t")
    saved_runs = pd.read_csv(OUT / "test-run-macro.tsv", sep="\t").set_index("run")
    predictions = prediction_manifest["predictions"]
    assert len(predictions) == 19 and {r["run"] for r in predictions} == {r["run"] for r in freeze["registry"]}
    checks = []
    for record in predictions:
        path = ROOT / record["path"]
        assert file_sha256(path) == record["sha256"]
        with np.load(path, allow_pickle=False) as archive:
            assert archive["target_ids"].tolist() == freeze["target_lists"]["test"]
            assert archive["gene_ids"].tolist() == freeze["gene_ids"]
            prediction = archive["prediction"]
        assert prediction.shape == truth.shape and np.isfinite(prediction).all()
        frame, macro = evaluate(truth, prediction, freeze["target_lists"]["test"])
        recorded = saved_targets.loc[saved_targets.run.eq(record["run"])]
        assert recorded.target_id.tolist() == frame.target_id.tolist()
        assert recorded.correlation_status.tolist() == frame.correlation_status.tolist()
        for metric in METRICS:
            np.testing.assert_allclose(recorded[metric], frame[metric], rtol=0, atol=1e-12, equal_nan=True)
            if macro[metric] is None:
                assert pd.isna(saved_runs.loc[record["run"], metric])
            else:
                assert np.isclose(saved_runs.loc[record["run"], metric], macro[metric], rtol=0, atol=1e-12)
        if record["family"] == "gnn":
            idx = freeze["zero_feature_node_indices"]
            assert float(abs(prediction[:, idx] - prediction[:, idx[:1]]).max()) == 0
        checks.append({"run": record["run"], "predictions_finite": True, "n_targets": len(frame), "metrics_match": True})
    assert len(saved_targets) == 285
    comparison = summarize_seeds(saved_runs.reset_index(), model_names(freeze["protocol"]))
    recorded_comparison = pd.read_csv(OUT / "seven-model-test-comparison.tsv", sep="\t")
    assert comparison.model.tolist() == recorded_comparison.model.tolist()
    for column in comparison.columns.drop("model"):
        np.testing.assert_allclose(comparison[column], recorded_comparison[column], rtol=0, atol=1e-12, equal_nan=True)
    assert comparison.n_runs.tolist() == [1, 1, 1, 1, 5, 5, 5]
    isolation = pd.read_csv(OUT / "isolation-per-run.tsv", sep="\t")
    for run, group in isolation.groupby("run"):
        assert group.n_targets.sum() == 15
        for metric in ["MAE", "RMSE"]:
            assert np.isclose(np.average(group[metric], weights=group.n_targets), saved_runs.loc[run, metric], rtol=0, atol=1e-12)
    assert not blocked
    result = {"status": "passed", "saved_model_instances_checked": len(checks), "per_target_rows_checked": len(saved_targets),
              "all_saved_metrics_recomputed": True, "five_seed_mean_and_sample_SD_verified": True,
              "all_frozen_files_unchanged": len(freeze["frozen_file_sha256"]), "source_test_archive_reopened": False,
              "unexpected_sealed_open_attempts": len(blocked), "test_set_retired": True,
              "fresh_inference_training_or_selection": False, "test_numerical_release_count": 1}
    write_json(OUT / "verification.json", result)
    pd.DataFrame(checks).to_csv(OUT / "verification-per-run.tsv", sep="\t", index=False)
    print(result)


if __name__ == "__main__":
    main()
