"""One final frozen-model evaluation; predictions are saved before labels open."""
from pathlib import Path
import platform
import sys
import time

import joblib
import numpy as np
import pandas as pd
import torch

from stage6B_common import (
    ROOT, OUT, SEALED, read_json, protected_snapshot, load_model, predict, freeze_report_paths,
)
from perturbgraph.evaluation.holdout import (
    assert_frozen_files, claim_test_release, file_sha256, load_final_test_rows, write_json,
)
from perturbgraph.evaluation.metrics import evaluate
from perturbgraph.training.gnn_inputs import load_graphsage_inputs
from perturbgraph.training.fit import ResourceMonitor


def main():
    freeze_path, freeze_digest_path = freeze_report_paths()
    expected_digest = freeze_digest_path.read_text(encoding="ascii").strip()
    if file_sha256(freeze_path) != expected_digest:
        raise ValueError("Freeze manifest checksum mismatch")
    freeze = read_json(freeze_path)
    if freeze["status"] != "passed":
        raise ValueError("Final-test freeze audit has not passed")
    if (OUT / "release-started.json").exists() or (OUT / "test-use-status.json").exists():
        raise FileExistsError("The final test release has already begun; no repeated evaluation or model development")
    gate = {"response_allowed": False, "blocked": 0}
    response_path = ROOT / freeze["protocol"]["response_archive"]
    def guard(event, args):
        if event == "open" and isinstance(args[0], (str, bytes)):
            value = args[0].decode() if isinstance(args[0], bytes) else args[0]
            path = Path(value)
            if path.name in SEALED and not (gate["response_allowed"] and path.resolve() == response_path.resolve()):
                gate["blocked"] += 1
                raise PermissionError("Final-test release gate blocks sealed archives")
    sys.addaudithook(guard)
    assert_frozen_files(ROOT, freeze["frozen_file_sha256"])
    protected = protected_snapshot()
    assert protected["sealed_archive_stats"] == freeze["sealed_archive_stats"]
    config = freeze["protocol"]
    torch.set_num_threads(config["CPU_threads"])
    torch.use_deterministic_algorithms(True)
    assert torch.version.cuda is None
    inputs = load_graphsage_inputs(ROOT)
    if list(inputs.gene_ids) != freeze["gene_ids"] or list(inputs.feature_names) != freeze["feature_names"]:
        raise ValueError("Frozen input order mismatch")
    test_ids = freeze["target_lists"]["test"]
    scaler = joblib.load(ROOT / "artifacts/stage3/feature-scaler.joblib")
    predictions = OUT / "predictions"
    predictions.mkdir(exist_ok=True)
    resources, prediction_records = [], []
    for entry in freeze["registry"]:
        path = predictions / f"{entry['run']}.npz"
        if path.exists():
            raise FileExistsError("Pre-existing final-test prediction will not be overwritten")
        with ResourceMonitor() as monitor:
            start = time.perf_counter()
            model, view, _ = load_model(entry, inputs)
            load_seconds = time.perf_counter() - start
            start = time.perf_counter()
            prediction = predict(model, view, entry, inputs, test_ids, scaler)
            prediction_seconds = time.perf_counter() - start
        np.savez_compressed(path, prediction=prediction, target_ids=np.array(test_ids), gene_ids=np.array(inputs.gene_ids))
        focus = freeze["zero_feature_node_indices"]
        zero_output_difference = float(abs(prediction[:, focus] - prediction[:, focus[:1]]).max())
        if entry["family"] == "gnn" and zero_output_difference != 0:
            raise ValueError("Unexpected zero-feature output distinguishability")
        prediction_records.append({"run": entry["run"], "model": entry["model"], "family": entry["family"],
                                   "seed": entry["seed"], "path": path.relative_to(ROOT).as_posix(),
                                   "sha256": file_sha256(path), "shape": list(prediction.shape), "dtype": str(prediction.dtype),
                                   "four_zero_output_nodes_max_difference": zero_output_difference})
        resources.append({"run": entry["run"], "model": entry["model"], "seed": entry["seed"],
                          "load_seconds": load_seconds, "prediction_seconds_15_targets": prediction_seconds,
                          **monitor.result, "CPU_threads": config["CPU_threads"]})
    # All predictions and their hashes exist before the first response access.
    write_json(OUT / "predictions-before-release.json", {"freeze_sha256": expected_digest, "predictions": prediction_records,
                                                        "test_response_opened": False})
    assert_frozen_files(ROOT, freeze["frozen_file_sha256"])
    claim_test_release(OUT / "release-started.json", expected_digest)
    gate["response_allowed"] = True
    label_start = time.perf_counter()
    if file_sha256(response_path) != freeze["expected_response_sha256"]:
        raise ValueError("Stage-2 response archive SHA256 differs from the frozen source")
    truth, access = load_final_test_rows(response_path, test_ids, inputs.gene_ids, freeze["fixed_splits"])
    label_seconds = time.perf_counter() - label_start
    gate["response_allowed"] = False
    assert truth.shape == (15, 2000)
    truth_path = OUT / "test-truth.npz"
    np.savez_compressed(truth_path, truth=truth, target_ids=np.array(test_ids), gene_ids=np.array(inputs.gene_ids))
    write_json(OUT / "test-use-status.json", {"status": "retired_from_model_development", "formal_test_release_count": 1,
               "freeze_sha256": expected_digest, "truth_sha256": file_sha256(truth_path),
               "all_19_predictions_saved_before_label_access": True,
               "permitted_future_use": "read-only verification of the same frozen predictions/metrics, not training, tuning or model selection"})
    frames, macro_rows = [], []
    for record in prediction_records:
        with np.load(ROOT / record["path"], allow_pickle=False) as archive:
            prediction = archive["prediction"]
        frame, macro = evaluate(truth, prediction, test_ids)
        frame.insert(0, "run", record["run"])
        frame.insert(1, "model", record["model"])
        frame.insert(2, "seed", record["seed"])
        frames.append(frame)
        macro_rows.append({"run": record["run"], "model": record["model"], "seed": record["seed"], **macro})
    pd.concat(frames, ignore_index=True).to_csv(OUT / "test-per-target.tsv", sep="\t", index=False)
    pd.DataFrame(macro_rows).to_csv(OUT / "test-run-macro.tsv", sep="\t", index=False)
    pd.DataFrame(resources).to_csv(OUT / "test-resources.tsv", sep="\t", index=False)
    assert_frozen_files(ROOT, freeze["frozen_file_sha256"])
    assert protected == protected_snapshot()
    write_json(OUT / "post-test-integrity.json", {"status": "passed", "frozen_file_count": len(freeze["frozen_file_sha256"]),
                                                "models_configs_graph_panel_splits_unchanged": True, "no_refitting_or_training": True,
                                                "sealed_archives_size_mtime_unchanged": True})
    write_json(OUT / "test-access-audit.json", {"status": "complete", "freeze_sha256": expected_digest, **access,
               "response_archive_sha256": freeze["expected_response_sha256"], "truth_copy_sha256": file_sha256(truth_path),
               "all_predictions_written_before_response_access": True, "prediction_instance_count": len(prediction_records),
               "selected_test_response_shape": list(truth.shape), "blocked_unexpected_archive_open_attempts": gate["blocked"],
               "other_expression_or_response_archives_opened": False, "response_load_seconds": label_seconds,
               "response_decode_policy": "single selected-row numeric decode; source ZIP byte seeking and integrity hashing are distinct from numerical rows",
               "python": platform.python_version(), "numpy": np.__version__, "torch": str(torch.__version__),
               "test_set_retired": True, "training_calls": 0, "hyperparameter_search": False})
    print("Final test completed: 19 frozen model instances x 15 targets; test set retired from development.")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        OUT.mkdir(parents=True, exist_ok=True)
        write_json(OUT / "evaluation-failure.json", {"status": "failed", "error_type": type(error).__name__, "message": str(error),
                                                  "release_marker_present": (OUT / "release-started.json").exists()})
        raise
