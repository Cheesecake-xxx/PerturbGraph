"""Synthetic protocol tests; never open the real test response archive."""
import json
import zipfile

import numpy as np
import pandas as pd
import pytest

from perturbgraph.evaluation.holdout import (
    assert_frozen_files, claim_test_release, file_sha256, load_final_test_rows, summarize_seeds,
)
from perturbgraph.evaluation.metrics import evaluate


def fixture_archive(path, *, fortran=False, mismatched_gene=False):
    ids = np.array(["train", "test_b", "validation", "test_a"])
    splits = np.array(["train", "test", "validation", "test"])
    y = np.array([[np.nan, np.nan], [2., 3.], [1e30, 1e30], [5., 7.]], dtype=np.float32)
    if fortran:
        y = np.asfortranarray(y)
    np.savez_compressed(path, target_ids=ids, splits=splits, gene_ids=np.array(["g2", "g1"] if mismatched_gene else ["g1", "g2"]), delta=y)
    return dict(zip(ids.tolist(), splits.tolist()))


def test_only_requested_test_rows_decoded_in_frozen_order(tmp_path, monkeypatch):
    path = tmp_path / "synthetic.npz"
    fixed = fixture_archive(path)
    original = zipfile.ZipFile.open
    opened = []
    def watched(self, name, *args, **kwargs):
        if name == "delta.npy":
            opened.append(name)
        return original(self, name, *args, **kwargs)
    monkeypatch.setattr(zipfile.ZipFile, "open", watched)
    y, audit = load_final_test_rows(path, ["test_a", "test_b"], ["g1", "g2"], fixed)
    np.testing.assert_array_equal(y, [[5., 7.], [2., 3.]])
    assert np.isfinite(y).all() and opened == ["delta.npy"]
    assert audit["numerical_rows_decoded"] == 2 and audit["source_rows"] == [3, 1]


@pytest.mark.parametrize("case", ["gene_order", "wrong_split", "missing_test", "duplicate_test", "fortran"])
def test_bad_frozen_metadata_or_format_rejected(tmp_path, case):
    path = tmp_path / "synthetic.npz"
    fixed = fixture_archive(path, fortran=case == "fortran", mismatched_gene=case == "gene_order")
    ids = ["test_a", "test_b"]
    if case == "wrong_split":
        fixed["train"] = "validation"
    elif case == "missing_test":
        ids = ["test_b"]
    elif case == "duplicate_test":
        ids = ["test_b", "test_b"]
    with pytest.raises(ValueError):
        load_final_test_rows(path, ids, ["g1", "g2"], fixed)


def test_release_is_exclusive_and_failed_freeze_detects_changes(tmp_path):
    path = tmp_path / "checkpoint.txt"
    path.write_text("frozen", encoding="utf-8")
    hashes = {"checkpoint.txt": file_sha256(path)}
    assert_frozen_files(tmp_path, hashes)
    path.write_text("changed", encoding="utf-8")
    with pytest.raises(ValueError, match="Frozen file"):
        assert_frozen_files(tmp_path, hashes)
    marker = tmp_path / "released.json"
    claim_test_release(marker, "freeze-hash")
    assert json.loads(marker.read_text())["freeze_sha256"] == "freeze-hash"
    with pytest.raises(FileExistsError):
        claim_test_release(marker, "different")


def test_equal_target_macro_constant_correlations_and_sample_seed_sd():
    truth = np.array([[1., 2., 3.], [3., 2., 1.]], dtype=np.float32)
    frame, macro = evaluate(truth, np.zeros_like(truth), ["a", "b"])
    assert frame.Pearson.isna().all() and macro["Pearson"] is None
    assert macro["MAE"] == 2 and macro["n_defined_Pearson"] == 0
    runs = pd.DataFrame([{"model": "neural", "MAE": v, "RMSE": v, "Pearson": np.nan, "Spearman": np.nan} for v in [1., 2., 3., 4., 5.]] +
                        [{"model": "baseline", "MAE": 2., "RMSE": 3., "Pearson": .4, "Spearman": .5}])
    summary = summarize_seeds(runs, ["baseline", "neural"]).set_index("model")
    assert np.isnan(summary.loc["baseline", "MAE_sd"])
    assert summary.loc["neural", "MAE_mean"] == 3
    assert summary.loc["neural", "MAE_sd"] == np.std([1, 2, 3, 4, 5], ddof=1)
    assert summary.loc["neural", "Pearson_defined_runs"] == 0
