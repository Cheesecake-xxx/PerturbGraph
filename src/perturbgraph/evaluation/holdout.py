"""Final-test mechanics only; no training or model-selection API."""
from pathlib import Path
import hashlib
import json
import zipfile

import numpy as np
import pandas as pd
from numpy.lib import format

METRICS = ["MAE", "RMSE", "Pearson", "Spearman"]


def file_sha256(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def assert_frozen_files(root, hashes):
    for relative, expected in hashes.items():
        if file_sha256(Path(root) / relative) != expected:
            raise ValueError(f"Frozen file changed: {relative}")


def claim_test_release(path, freeze_sha256):
    """Exclusive marker is written before label access and never auto-removed."""
    with Path(path).open("x", encoding="utf-8") as handle:
        json.dump({"status": "final_test_unsealing_started", "freeze_sha256": freeze_sha256,
                   "no_retry_or_model_development": True}, handle, ensure_ascii=False, indent=2)
        handle.write("\n")


def load_final_test_rows(path, test_ids, gene_ids, fixed_splits):
    """Decode only the selected test rows, once, in the frozen requested order.

    NPZ's compressed member is opened once; seeking can decompress skipped
    bytes but only the selected 15 rows are turned into numerical responses.
    This function must only be called after a successful external freeze gate.
    """
    test_ids, gene_ids = list(test_ids), list(gene_ids)
    if len(test_ids) != len(set(test_ids)) or len(gene_ids) != len(set(gene_ids)):
        raise ValueError("Frozen target/gene IDs must be unique")
    with np.load(path, allow_pickle=False) as archive:
        ids, splits, genes = archive["target_ids"].tolist(), archive["splits"].tolist(), archive["gene_ids"].tolist()
    if len(ids) != len(set(ids)) or len(ids) != len(splits) or dict(zip(ids, splits)) != fixed_splits:
        raise ValueError("Response archive target split differs from the frozen split")
    if genes != gene_ids or set(test_ids) != {gene for gene, split in fixed_splits.items() if split == "test"}:
        raise ValueError("Frozen test targets or gene order differ from the response archive")
    positions = {gene: i for i, gene in enumerate(ids)}
    selected = sorted((positions[gene], gene) for gene in test_ids)
    rows = {}
    with zipfile.ZipFile(path) as archive, archive.open("delta.npy") as stream:
        version = format.read_magic(stream)
        if version == (1, 0):
            shape, fortran, dtype = format.read_array_header_1_0(stream)
        elif version == (2, 0):
            shape, fortran, dtype = format.read_array_header_2_0(stream)
        else:
            raise ValueError("Unsupported response NPY format")
        if fortran or dtype.hasobject or dtype.kind != "f" or shape != (len(ids), len(genes)):
            raise ValueError("Unsupported response shape, dtype or memory layout")
        offset, row_bytes = stream.tell(), len(genes) * dtype.itemsize
        for index, gene in selected:
            stream.seek(offset + index * row_bytes)
            payload = stream.read(row_bytes)
            if len(payload) != row_bytes:
                raise ValueError("Truncated final-test response row")
            rows[gene] = np.frombuffer(payload, dtype=dtype).copy()
    response = np.stack([rows[gene] for gene in test_ids])
    if not np.isfinite(response).all():
        raise ValueError("Nonfinite final-test responses")
    return response, {"source_array_shape": list(shape), "dtype": str(dtype),
                       "source_rows": [positions[gene] for gene in test_ids],
                       "decoded_target_ids": test_ids, "numerical_rows_decoded": len(rows),
                       "delta_member_open_count": 1}


def summarize_seeds(run_metrics, model_order):
    """Aggregate independent metric runs; never average prediction vectors."""
    rows = []
    for model in model_order:
        group = run_metrics.loc[run_metrics.model.eq(model)]
        if group.empty:
            raise ValueError("Missing frozen model result")
        row = {"model": model, "n_runs": len(group)}
        for metric in METRICS:
            values = group[metric]
            row.update({metric + "_mean": values.mean(), metric + "_sd": values.std(ddof=1) if len(group) > 1 else np.nan,
                        metric + "_min": values.min(), metric + "_max": values.max(),
                        metric + "_defined_runs": int(values.notna().sum())})
        rows.append(row)
    return pd.DataFrame(rows)
