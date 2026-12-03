"""Read-only audit helpers. These functions neither filter data nor choose features."""
from __future__ import annotations

import re
import numpy as np
import pandas as pd
from scipy import sparse


def classify_guide(guide, perturbation):
    """Trace dual-guide labels conservatively; never equate missing reads with NegCtrl.

    Semicolon-separated entries come from the scPerturb '__' replacement. Repeated
    entries are label representations, not independent guides or replicates.
    """
    result = {"category": "unknown", "targets": "", "annotation_consistent": False,
              "reason": "unrecognized_guide"}
    if pd.isna(guide) or not str(guide).strip():
        return {**result, "reason": "missing_guide"}
    parts = re.split(r";|__", str(guide))
    if all(p == "no_reads_found" for p in parts):
        return {**result, "category": "no_reads_found", "reason": "no_guide_reads_label",
                "annotation_consistent": str(perturbation) == "control"}
    if any(p == "no_reads_found" or not p for p in parts):
        return {**result, "reason": "mixed_or_empty_guide_entries"}
    pair = parts[0].split("_")
    if len(pair) != 2:
        return {**result, "reason": "not_dual_guide_format"}
    # The first component defines targets in official scPerturb code. Some
    # second components carry a numeric construct suffix; preserve it as opaque
    # identity, not as a third gene or proof of a different sgRNA sequence.
    if any(p != parts[0] and not re.fullmatch(re.escape(parts[0])+r"_\d+",p) for p in parts[1:]):
        return {**result, "reason": "discordant_guide_entries"}
    targets = sorted({token for token in pair if not token.startswith("NegCtrl")})
    if not targets:
        expected = "control"
        category = "NegCtrl"
    elif len(targets) == 1:
        expected = targets[0] if any(t.startswith("NegCtrl") for t in pair) else "_".join(pair)
        category = "single_gene"
    elif len(targets) == 2:
        expected = "_".join(pair)
        category = "combination"
    else:
        return result
    return {"category": category, "targets": "+".join(targets),
            "annotation_consistent": str(perturbation) == expected,
            "reason": "explicit_dual_NegCtrl" if not targets else "parsed_dual_guide"}


def numeric_summary(values):
    values = np.asarray(values, dtype=np.float64)
    finite = values[np.isfinite(values)]
    return {"n": len(values), "nan": int(np.isnan(values).sum()),
            "infinite": int(np.isinf(values).sum()),
            **({key: float(value) for key, value in zip(
                ["min", "p01", "p05", "median", "p95", "p99", "max"],
                np.quantile(finite, [0, .01, .05, .5, .95, .99, 1]))} if len(finite) else {})}


def scan_csr(group, mitochondrial, rows_per_block=512):
    """Scan compressed CSR arrays in bounded row blocks; only summary vectors are dense."""
    shape = tuple(int(x) for x in group.attrs["shape"])
    n_obs, n_vars = shape
    ptr = group["indptr"][:]  # O(n_cells), never O(n_cells * n_genes).
    if len(ptr) != n_obs + 1 or ptr[0] != 0 or np.any(np.diff(ptr) < 0):
        raise ValueError("Malformed CSR row pointers")
    if ptr[-1] != len(group["data"]) or len(group["indices"]) != len(group["data"]):
        raise ValueError("CSR array lengths disagree")
    counts, detected, mito = (np.zeros(n_obs, dtype=np.float64) for _ in range(3))
    gene_counts = np.zeros(n_vars, dtype=np.float64)
    gene_detected = np.zeros(n_vars, dtype=np.int64)
    stats = {"nan": 0, "infinite": 0, "negative": 0, "explicit_zero": 0,
             "noninteger_finite": 0, "out_of_range_indices": 0,
             "noncanonical_blocks": 0, "min_stored": None, "max_stored": None}
    for start in range(0, n_obs, rows_per_block):
        end = min(start + rows_per_block, n_obs)
        lo, hi = int(ptr[start]), int(ptr[end])
        values, indices = group["data"][lo:hi], group["indices"][lo:hi]
        if np.any((indices < 0) | (indices >= n_vars)):
            raise ValueError("Out-of-range CSR column index")
        finite = np.isfinite(values)
        for key, number in {
            "nan": np.isnan(values).sum(), "infinite": np.isinf(values).sum(),
            "negative": (values < 0).sum(), "explicit_zero": (values == 0).sum(),
            "noninteger_finite": (values[finite] != np.floor(values[finite])).sum(),
        }.items():
            stats[key] += int(number)
        if finite.any():
            mn, mx = float(values[finite].min()), float(values[finite].max())
            stats["min_stored"] = mn if stats["min_stored"] is None else min(mn, stats["min_stored"])
            stats["max_stored"] = mx if stats["max_stored"] is None else max(mx, stats["max_stored"])
        local_ptr = ptr[start:end + 1] - lo
        block = sparse.csr_matrix((values, indices, local_ptr), shape=(end-start, n_vars))
        stats["noncanonical_blocks"] += int(not block.has_canonical_format)
        counts[start:end] = np.asarray(block.sum(axis=1, dtype=np.float64)).reshape(-1)
        positive = sparse.csr_matrix((values > 0, indices, local_ptr), shape=block.shape)
        detected[start:end] = np.asarray(positive.sum(axis=1)).reshape(-1)
        mito[start:end] = np.asarray(block[:, mitochondrial].sum(axis=1,dtype=np.float64)).reshape(-1)
        gene_counts += np.bincount(indices, weights=values.astype(np.float64), minlength=n_vars)
        gene_detected += np.bincount(indices[values > 0], minlength=n_vars)
    nnz = int(len(group["data"]))
    stats.update(shape=list(shape), dtype=str(group["data"].dtype), encoding="csr_matrix",
                 stored_entries=nnz, implicit_zeros=n_obs*n_vars-nnz,
                 storage_density=nnz/(n_obs*n_vars), pointer_integrity="passed")
    qc = pd.DataFrame({"x_total_counts": counts, "x_detected_genes": detected,
                       "x_mito_counts": mito,
                       "x_pct_mito": np.divide(100*mito, counts, out=np.full(n_obs,np.nan), where=counts>0)})
    genes = pd.DataFrame({"x_total_counts": gene_counts, "x_detected_cells": gene_detected})
    return stats, qc, genes


def scan_csc(group, mitochondrial, columns_per_block=32):
    """Read CSC as bounded CSR blocks of its transpose; never transpose the full X."""
    class TransposedView:
        attrs = {"shape": tuple(reversed(group.attrs["shape"]))}

        def __getitem__(self, key):
            return group[key]

    n_obs, n_vars = (int(x) for x in group.attrs["shape"])
    stats, original_genes, original_cells = scan_csr(
        TransposedView(), np.zeros(n_obs,dtype=bool), rows_per_block=columns_per_block)
    mitochondrial_counts = np.zeros(n_obs,dtype=np.float64)
    ptr = group["indptr"][:]
    for column in np.flatnonzero(mitochondrial):
        lo, hi = int(ptr[column]), int(ptr[column+1])
        mitochondrial_counts += np.bincount(group["indices"][lo:hi],
            weights=group["data"][lo:hi].astype(np.float64),minlength=n_obs)
    counts = original_cells.x_total_counts.to_numpy()
    qc = pd.DataFrame({"x_total_counts":counts,
        "x_detected_genes":original_cells.x_detected_cells.to_numpy(),
        "x_mito_counts":mitochondrial_counts,
        "x_pct_mito":np.divide(100*mitochondrial_counts,counts,out=np.full(n_obs,np.nan),where=counts>0)})
    genes = pd.DataFrame({"x_total_counts":original_genes.x_total_counts.to_numpy(),
                         "x_detected_cells":original_genes.x_detected_genes.to_numpy(dtype=np.int64)})
    stats.update(shape=[n_obs,n_vars],encoding="csc_matrix",columns_per_block=columns_per_block)
    return stats,qc,genes
