"""Audit the verified h5ad read-only. No normalization, filtering, splitting or fitting."""
from __future__ import annotations

import json
from pathlib import Path
import sys
import time
from datetime import datetime, timezone

import h5py
import numpy as np
import pandas as pd
import psutil
from anndata.io import read_elem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from perturbgraph.data_audit import classify_guide, numeric_summary, scan_csr, scan_csc

OUT = ROOT / "reports/data-audit"
INTERIM = ROOT / "data/interim/norman2019-audit"
PATH = ROOT / "data/raw/NormanWeissman2019_filtered.h5ad"


def default(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    raise TypeError(type(value).__name__)


def save(name, obj):
    (OUT / name).write_text(json.dumps(obj, default=default, ensure_ascii=False,
                                     indent=2, allow_nan=False) + "\n", encoding="utf-8")


def profiles(frame):
    result = {}
    for name in frame:
        series = frame[name]
        text = series.astype("string")
        entry = {"dtype": str(series.dtype), "missing": int(series.isna().sum()),
                 "blank_strings": int(text.str.strip().eq("").sum()),
                 "literal_missing_tokens": int(text.str.lower().isin(["nan", "none", "null", "na"]).sum()),
                 "nunique_nonmissing": int(series.nunique()),
                 "examples": text.dropna().unique()[:8].tolist()}
        if pd.api.types.is_numeric_dtype(series):
            entry["numeric"] = numeric_summary(series.to_numpy(dtype=float, na_value=np.nan))
        if series.nunique() <= 300:
            entry["value_counts"] = {str(k): int(v) for k,v in series.value_counts(dropna=False).items() if v > 0}
        result[str(name)] = entry
    return result


def group_qc(frame, by):
    result = []
    for key, subset in frame.groupby(by, observed=True, dropna=False):
        if not isinstance(key, tuple):
            key = (key,)
        result.append({**dict(zip(by,key)), "n_cells": len(subset),
                       **{c:numeric_summary(subset[c]) for c in ["x_total_counts","x_detected_genes","x_pct_mito"]},
                       "provided_good_coverage_true": int(subset["author_good_coverage"].sum()),
                       "provided_number_of_cells_one": int(subset["author_number_of_cells_one"].sum()),
                       "author_single_cell_flag": int(subset["author_single_cell_flag"].sum())})
    return result


def main():
    started = time.monotonic()
    OUT.mkdir(parents=True, exist_ok=True)
    INTERIM.mkdir(parents=True, exist_ok=True)
    verification = json.loads((ROOT / "reports/download-audit/download-verification.json").read_text(encoding="utf-8"))
    assert verification["status"] == "verified" and PATH.stat().st_size == 698680199
    before = PATH.stat()
    with h5py.File(PATH, "r") as handle:
        obs, var = read_elem(handle["obs"]), read_elem(handle["var"])
        n_obs, n_vars = len(obs), len(var)
        print(f"READ_METADATA n_obs={n_obs} n_vars={n_vars}", flush=True)
        inventory = []
        def visit(name, item):
            inventory.append({"path": name, "type": "dataset" if isinstance(item,h5py.Dataset) else "group",
                              "shape": list(item.shape) if isinstance(item,h5py.Dataset) else None,
                              "dtype": str(item.dtype) if isinstance(item,h5py.Dataset) else None,
                              "compression": item.compression if isinstance(item,h5py.Dataset) else None,
                              "attrs": dict(item.attrs)})
        handle.visititems(visit)
        save("hdf5-inventory.json", inventory)
        save("metadata-profiles.json", {"obs":profiles(obs), "var":profiles(var)})
        encoding = handle["X"].attrs.get("encoding-type")
        if encoding not in {"csr_matrix","csc_matrix"}:
            raise RuntimeError(f"Unsupported encoding: {encoding}")
        scanner = scan_csr if encoding == "csr_matrix" else scan_csc
        mito_mask = np.asarray(var.index.astype(str).str.upper().str.startswith("MT-"))
        matrix_stats, qc, genes = scanner(handle["X"], mito_mask)
        assert matrix_stats["shape"] == [n_obs,n_vars]
        print("SCANNED_X", json.dumps(matrix_stats), flush=True)
        additional = {}
        if "layers" in handle:
            for key in handle["layers"]:
                item = handle["layers"][key]
                if isinstance(item,h5py.Group) and item.attrs.get("encoding-type") == "csr_matrix":
                    additional["layers/"+key] = scan_csr(item, mito_mask)[0]
                else:
                    raise RuntimeError(f"Review additional matrix encoding: layers/{key}")
        raw_present = "raw" in handle and isinstance(handle["raw"],h5py.Group) and "X" in handle["raw"]
        if raw_present:
            raw_vars = read_elem(handle["raw/var"])
            raw_mito = np.asarray(raw_vars.index.astype(str).str.upper().str.startswith("MT-"))
            additional["raw/X"] = scan_csr(handle["raw/X"],raw_mito)[0]
        structure = {
            "read_method": "h5py.File(mode='r'); AnnData read_elem for obs/var metadata only",
            "n_obs": n_obs, "n_vars": n_vars, "obs_columns": list(obs.columns),
            "var_columns": list(var.columns), "obs_index_name": obs.index.name,
            "var_index_name": var.index.name,
            "obs_duplicate_index_excess": int(obs.index.duplicated().sum()),
            "var_duplicate_index_excess": int(var.index.duplicated().sum()),
            "obs_missing_index": int(obs.index.isna().sum()),
            "var_missing_index": int(var.index.isna().sum()),
            "obs_blank_index": int((obs.index.astype(str).str.strip()=="").sum()),
            "var_blank_index": int((var.index.astype(str).str.strip()=="").sum()),
            "X": matrix_stats, "layers_group_exists": "layers" in handle,
            "layers": list(handle["layers"]) if "layers" in handle else [],
            "raw_key_exists": "raw" in handle, "raw_present": bool(raw_present),
            "additional_matrices": additional, "uns_keys": list(handle["uns"]) if "uns" in handle else [],
            "obsm_keys": list(handle["obsm"]) if "obsm" in handle else [],
            "obsp_keys": list(handle["obsp"]) if "obsp" in handle else [],
            "mitochondrial_symbol_rule": "case-insensitive MT- prefix; descriptive QC only",
            "n_mitochondrial_genes": int(mito_mask.sum()),
            "gene_symbol_examples": var.index.astype(str)[:20].tolist(),
        }

    duplicates = var.loc[var.index.duplicated(keep=False)].copy()
    duplicates.to_csv(OUT / "duplicate-gene-symbols.tsv", sep="\t", index=True)
    id_stats = {}
    for column in var:
        if any(key in column.lower() for key in ["ensembl", "ensemble", "gene_id", "symbol"]):
            nonmissing = var[column].dropna()
            id_stats[column] = {"missing":int(var[column].isna().sum()),
                                "duplicate_excess":int(nonmissing.duplicated().sum()),
                                "duplicate_unique_values":int(nonmissing[nonmissing.duplicated(keep=False)].nunique())}
    structure["gene_identifier_columns"] = id_stats
    structure["zero_expression_cells"] = int(qc.x_total_counts.eq(0).sum())
    structure["zero_expression_genes"] = int(genes.x_total_counts.eq(0).sum())
    structure["count_like_values"] = all(matrix_stats[key]==0 for key in ["nan","infinite","negative","noninteger_finite"])
    qc.index = obs.index
    assert {"guide_id","perturbation","gemgroup"} <= set(obs.columns), "Missing required observed fields"
    labels = pd.DataFrame([classify_guide(g,p) for g,p in zip(obs.guide_id,obs.perturbation)],index=obs.index)
    cells = pd.concat([obs,labels,qc],axis=1)
    cells["audit_gemgroup"] = cells.gemgroup.astype("string").fillna("[missing]")
    cells["author_good_coverage"] = cells["good_coverage"].astype("string").str.lower().eq("true").fillna(False)
    cells["author_number_of_cells_one"] = pd.to_numeric(cells["number_of_cells"],errors="coerce").eq(1)
    cells["author_single_cell_flag"] = cells.author_good_coverage & cells.author_number_of_cells_one
    cells["audit_NegCtrl_author_qc_flag"] = (cells.category.eq("NegCtrl") & cells.annotation_consistent &
        cells.author_single_cell_flag & np.isfinite(cells.x_total_counts) & cells.x_total_counts.gt(0))
    control_identity = cells.guide_id.astype("string").str.split(";").str[0]
    cells["audit_author_exception_control"] = cells.category.eq("NegCtrl") & control_identity.eq("NegCtrl1_NegCtrl0")
    cells["audit_reliable_NegCtrl_candidate"] = cells.audit_NegCtrl_author_qc_flag & ~cells.audit_author_exception_control
    cells["audit_primary_NegCtrl0_candidate"] = cells.audit_NegCtrl_author_qc_flag & control_identity.eq("NegCtrl0_NegCtrl0")
    comparisons = {}
    for existing, computed in [("ncounts","x_total_counts"),("ngenes","x_detected_genes"),("percent_mito","x_pct_mito")]:
        if existing in cells:
            original = pd.to_numeric(cells[existing],errors="coerce").to_numpy(dtype=float)
            calculated = cells[computed].to_numpy()
            comparable = np.isfinite(original)&np.isfinite(calculated)
            comparisons[existing] = {"computed":computed,"comparable":int(comparable.sum()),
                "matches_absolute_tolerance_1e-5":int(np.isclose(original[comparable],calculated[comparable],atol=1e-5,rtol=0).sum()),
                "max_abs_difference":float(np.abs(original[comparable]-calculated[comparable]).max()) if comparable.any() else None}
    structure["provided_qc_comparisons"] = comparisons
    for existing, computed in [("ncounts","x_total_counts"),("ncells","x_detected_cells")]:
        a = pd.to_numeric(var[existing],errors="coerce").to_numpy(dtype=float)
        b = genes[computed].to_numpy(dtype=float)
        structure.setdefault("provided_gene_qc_comparisons",{})[existing] = {
            "computed":computed,"matches_absolute_tolerance_1e-5":int(np.isclose(a,b,atol=1e-5,rtol=0).sum()),
            "max_abs_difference":float(np.abs(a-b).max())}
    structure["numeric_metadata_missing_or_infinite"] = {
        group:{column:{"missing":int(frame[column].isna().sum()),
                       "infinite":int(np.isinf(frame[column].to_numpy(dtype=float)).sum())}
               for column in frame if pd.api.types.is_numeric_dtype(frame[column])}
        for group,frame in [("obs",obs),("var",var)]}
    save("structure.json",structure)
    genes.index = var.index
    genes.to_csv(INTERIM / "gene-summary.tsv.gz",sep="\t",compression="gzip")
    cells.to_csv(INTERIM / "cell-label-qc.tsv.gz",sep="\t",compression="gzip",index=True)
    category_counts = {key:int(cells.category.eq(key).sum()) for key in ["NegCtrl","no_reads_found","single_gene","combination","unknown"]}
    assert sum(category_counts.values()) == n_obs
    pd.crosstab(cells.category,cells.audit_gemgroup,dropna=False).to_csv(OUT/"category-by-gemgroup.tsv",sep="\t")
    cells.groupby(["perturbation","category","targets","guide_id","audit_gemgroup"],observed=True,dropna=False).size().rename("n_cells").reset_index().to_csv(OUT/"condition-guide-gemgroup.tsv",sep="\t",index=False)
    ctrl_dist = cells.loc[cells.audit_reliable_NegCtrl_candidate,"audit_gemgroup"].value_counts(normalize=True)
    target_rows = []
    for target, subset in cells.loc[cells.category.eq("single_gene")].groupby("targets",observed=True):
        dist = subset.audit_gemgroup.value_counts(normalize=True)
        groups = dist.index.union(ctrl_dist.index)
        target_rows.append({"target":target,"n_cells":len(subset),
            "n_cells_author_single_cell_flag":int(subset.author_single_cell_flag.sum()),
            "n_distinct_guide_id_labels":int(subset.guide_id.nunique()),
            "n_distinct_cassette_tokens":len(set(p for g in subset.guide_id.astype(str) for p in g.replace('__',';').split(';'))),
            "n_gemgroups":int(subset.audit_gemgroup.nunique()),
            "max_gemgroup_fraction":float(dist.max()),
            "gemgroups_without_reliable_controls": ";".join(sorted(set(dist.index)-set(ctrl_dist.index))),
            "gemgroup_total_variation_vs_controls":float((dist.reindex(groups,fill_value=0)-ctrl_dist.reindex(groups,fill_value=0)).abs().sum()/2),
            "target_symbol_present_in_var":bool(target in var.index),
            "annotation_mismatches":int((~subset.annotation_consistent).sum())})
    targets = pd.DataFrame(target_rows).sort_values("target")
    targets.to_csv(OUT/"single-target-summary.tsv",sep="\t",index=False)
    cells.groupby(["perturbation","category","targets"],observed=True,dropna=False).agg(
        n_cells=("category","size"), n_distinct_guide_id_labels=("guide_id","nunique"),
        n_gemgroups=("audit_gemgroup","nunique"), n_author_single_cells=("author_single_cell_flag","sum")
    ).reset_index().to_csv(OUT/"all-condition-summary.tsv",sep="\t",index=False)
    cells.loc[cells.category.eq("unknown")|~cells.annotation_consistent].groupby(
        ["guide_id","perturbation","category","reason"],observed=True,dropna=False).size().rename("n_cells").reset_index().to_csv(OUT/"unrecognized-or-discordant-labels.tsv",sep="\t",index=False)
    save("label-summary.json",{
        "n_cells":n_obs,"categories_from_guide_id":category_counts,
        "n_unique_observed_perturbation_labels":int(obs.perturbation.nunique()),
        "n_unique_observed_guide_id_labels":int(obs.guide_id.nunique()),
        "annotation_mismatches":int((~cells.annotation_consistent).sum()),
        "n_single_gene_targets":len(targets),
        "n_combination_conditions":int(cells.loc[cells.category.eq('combination'),'targets'].nunique()),
        "single_target_cell_count_summary":numeric_summary(targets.n_cells),
        "targets_meeting_raw_cell_counts":{str(k):int(targets.n_cells.ge(k).sum()) for k in [30,50,100,200,500]},
        "targets_meeting_author_flag_cell_counts":{str(k):int(targets.n_cells_author_single_cell_flag.ge(k).sum()) for k in [30,50,100,200,500]},
        "single_targets_missing_from_var":targets.loc[~targets.target_symbol_present_in_var,'target'].tolist(),
        "targets_by_n_gemgroups":{str(k):int(v) for k,v in targets.n_gemgroups.value_counts().items()},
        "targets_by_n_guide_id_labels":{str(k):int(v) for k,v in targets.n_distinct_guide_id_labels.value_counts().items()},
        "guide_count_definition":"Unique observed compound guide_id labels and cassette tokens, not independently confirmed sgRNA sequences or biological replicates",
        "no_data_split_or_feature_selection":True,
    })
    controls = cells.loc[cells.category.isin(["NegCtrl","no_reads_found"])].copy()
    controls.groupby("guide_id",observed=True).agg(n_cells=("guide_id","size"),
        n_author_single_cells=("author_single_cell_flag","sum"),
        median_RNA_counts=("x_total_counts","median"),median_detected_genes=("x_detected_genes","median"),
        median_mito_percent=("x_pct_mito","median")).reset_index().to_csv(OUT/"control-guide-summary.tsv",sep="\t",index=False)
    pd.crosstab(controls.guide_id,controls.audit_gemgroup,dropna=False).to_csv(OUT/"control-guide-by-gemgroup.tsv",sep="\t")
    expanded = cells.loc[cells.targets.ne("")].copy()
    expanded["individual_target"] = expanded.targets.str.split("+")
    expanded = expanded.explode("individual_target")
    expanded.groupby(["individual_target","category","audit_gemgroup"],observed=True).agg(
        n_cells=("guide_id","size"),n_distinct_guide_id_labels=("guide_id","nunique")
    ).reset_index().to_csv(OUT/"individual-target-by-class-and-gemgroup.tsv",sep="\t",index=False)
    label_summary_path = OUT/"label-summary.json"
    label_summary = json.loads(label_summary_path.read_text(encoding="utf-8"))
    label_summary["nperts_mismatches"] = int((pd.to_numeric(cells.nperts).to_numpy() != cells.category.map(
        {"NegCtrl":0,"no_reads_found":0,"single_gene":1,"combination":2}).to_numpy()).sum())
    label_summary["guide_label_suffix_examples"] = [str(x) for x in cells.guide_id.unique()
        if str(x).split(';')[-1] != str(x).split(';')[0]]
    label_summary["single_gene_author_flag_cells"] = int((cells.category.eq('single_gene') & cells.author_single_cell_flag).sum())
    save("label-summary.json",label_summary)
    control_info = {
        "candidate_rule":"Explicit dual NegCtrl + annotation consistency + good_coverage True + number_of_cells == 1 + positive finite X count sum, excluding author-excluded NegCtrl1_NegCtrl0; audit candidates only",
        "primary_candidate_rule":"NegCtrl0_NegCtrl0 plus the same author single-cell and positive finite RNA-count checks",
        "n_explicit_NegCtrl":category_counts["NegCtrl"],"n_no_reads_found":category_counts["no_reads_found"],
        "n_NegCtrl_with_author_qc_before_control_exception":int(cells.audit_NegCtrl_author_qc_flag.sum()),
        "n_author_exception_control_raw":int(cells.audit_author_exception_control.sum()),
        "n_author_exception_control_author_qc":int((cells.audit_author_exception_control&cells.audit_NegCtrl_author_qc_flag).sum()),
        "n_reliable_NegCtrl_candidates":int(cells.audit_reliable_NegCtrl_candidate.sum()),
        "n_primary_NegCtrl0_candidates":int(cells.audit_primary_NegCtrl0_candidate.sum()),
        "n_NegCtrl_failing_author_single_cell_flag":int((cells.category.eq('NegCtrl') & ~cells.author_single_cell_flag).sum()),
        "n_control_label_cells":int(cells.perturbation.astype(str).eq('control').sum()),
        "NegCtrl_guide_counts":{str(k):int(v) for k,v in cells.loc[cells.category.eq('NegCtrl'),'guide_id'].value_counts().items() if v>0},
        "reliable_candidate_guide_counts":{str(k):int(v) for k,v in cells.loc[cells.audit_reliable_NegCtrl_candidate,'guide_id'].value_counts().items() if v>0},
        "reliable_candidates_by_gemgroup":{str(k):int(v) for k,v in cells.loc[cells.audit_reliable_NegCtrl_candidate,'audit_gemgroup'].value_counts().sort_index().items()},
        "primary_candidates_by_gemgroup":{str(k):int(v) for k,v in cells.loc[cells.audit_primary_NegCtrl0_candidate,'audit_gemgroup'].value_counts().sort_index().items()},
        "category_qc":group_qc(cells,["category"]),
        "control_qc_by_gemgroup":group_qc(controls,["category","audit_gemgroup"]),
        "reliable_candidate_qc_by_gemgroup":group_qc(cells.loc[cells.audit_reliable_NegCtrl_candidate],["audit_gemgroup"]),
        "primary_candidate_qc":group_qc(cells.loc[cells.audit_primary_NegCtrl0_candidate],["category"]),
        "primary_candidate_qc_by_gemgroup":group_qc(cells.loc[cells.audit_primary_NegCtrl0_candidate],["audit_gemgroup"]),
        "descriptive_tails_not_filtering":{name:{"mito_over_10_percent":int(subset.x_pct_mito.gt(10).sum()),
            "mito_over_20_percent":int(subset.x_pct_mito.gt(20).sum()),"RNA_counts_under_1000":int(subset.x_total_counts.lt(1000).sum())}
            for name,subset in [("all_cells",cells),("all_NegCtrl",controls),
                                ("primary_NegCtrl0_candidates",cells.loc[cells.audit_primary_NegCtrl0_candidate])]},
        "author_single_cell_definition_source":"Perturbseq_GI/perturbseq/cell_population.py:203; author notebook GI_generate_populations cell 5",
        "known_author_control_exception":"GI_generate_populations cell 8 excludes NegCtrl1_NegCtrl0; excluded from candidate masks here without guessing a biological reason",
    }
    save("control-audit.json",control_info)
    after = PATH.stat()
    assert before.st_size==after.st_size and before.st_mtime_ns==after.st_mtime_ns, "Raw file metadata changed during audit"
    save("execution.json",{"completed_at_utc":datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds":round(time.monotonic()-started,2),
        "ending_process_rss_mib":round(psutil.Process().memory_info().rss/2**20,2),
        "peak_process_working_set_mib":round(getattr(psutil.Process().memory_info(),'peak_wset',psutil.Process().memory_info().rss)/2**20,2),
        "raw_size_and_mtime_unchanged":True,"dense_expression_matrix_created":False,
        "training_performed":False,"data_split_performed":False,"feature_selection_performed":False})
    print("AUDIT_COMPLETE",json.dumps({"n_obs":n_obs,"n_vars":n_vars,"categories":category_counts,
                                         "single_targets":len(targets),"reliable_controls":control_info['n_reliable_NegCtrl_candidates']}),flush=True)


if __name__ == "__main__":
    main()
