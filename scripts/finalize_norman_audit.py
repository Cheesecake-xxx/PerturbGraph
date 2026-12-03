"""Cross-check audit artifacts and preserve raw-file checksum after the read-only scan."""
import hashlib
import json
from pathlib import Path
import sys
from datetime import datetime, timezone
import h5py
import pandas as pd
from anndata.io import read_elem

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports/data-audit"


def read(name):
    return json.loads((OUT/name).read_text(encoding="utf-8"))


def main():
    structure, labels, control = read("structure.json"),read("label-summary.json"),read("control-audit.json")
    targets = pd.read_csv(OUT/"single-target-summary.tsv",sep="\t")
    with h5py.File(ROOT/"data/raw/NormanWeissman2019_filtered.h5ad","r") as handle:
        obs,var = read_elem(handle['obs']),read_elem(handle['var'])
    reference = pd.read_csv(ROOT/"reports/evidence/norman-author-guide-reference.csv")
    reference_counts = reference.groupby("gene")["protospacer"].nunique()
    targets["author_reference_distinct_protospacers"] = targets.target.map(reference_counts).astype("Int64")
    targets["author_reference_status"] = targets.target.map(lambda x:"reference_available" if x in reference_counts.index else "not_in_reference_table")
    targets.to_csv(OUT/"single-target-summary.tsv",sep="\t",index=False)
    aliases = {"C19orf26":"CBARP","C3orf72":"FOXL2NB","KIAA1804":"RP5-862P8.2","RHOXF2":"RHOXF2B"}
    annotation = [{"raw_target":a,"author_proposed_symbol":b,"raw_symbol_in_var":a in var.index,
                   "proposed_symbol_in_var":b in var.index,
                   "interpretation":"guide targeting ambiguity, not a safe automatic alias" if a=='RHOXF2' else "historical annotation mapping from original author notebook; review before preprocessing",
                   "automatically_applied":False} for a,b in aliases.items()]
    (OUT/"target-annotation-review.json").write_text(json.dumps(annotation,indent=2),encoding="utf-8")
    assert sum(labels['categories_from_guide_id'].values())==structure['n_obs']==len(obs)
    assert int(targets.n_cells.sum())==labels['categories_from_guide_id']['single_gene']
    assert labels['annotation_mismatches']==labels['nperts_mismatches']==0
    assert int(pd.read_csv(OUT/'condition-guide-gemgroup.tsv',sep='\t').n_cells.sum())==len(obs)
    assert sum(control['primary_candidates_by_gemgroup'].values())==control['n_primary_NegCtrl0_candidates']
    assert sum(control['reliable_candidates_by_gemgroup'].values())==control['n_reliable_NegCtrl_candidates']
    assert not any(k.startswith('NegCtrl1_') for k in control['reliable_candidate_guide_counts'])
    assert all(v['missing']==0 for group in read('metadata-profiles.json').values() for v in group.values())
    path=ROOT/'data/raw/NormanWeissman2019_filtered.h5ad'
    md5,sha=hashlib.md5(),hashlib.sha256()
    with path.open('rb') as handle:
        while block:=handle.read(4*1024*1024):
            md5.update(block);sha.update(block)
    verification=json.loads((ROOT/'reports/download-audit/download-verification.json').read_text(encoding='utf-8'))
    assert path.stat().st_size==verification['size_bytes'] and md5.hexdigest()==verification['md5'] and sha.hexdigest()==verification['sha256']
    final={'status':'passed','checked_at_utc':datetime.now(timezone.utc).isoformat(),
           'raw_size_bytes':path.stat().st_size,'md5_after_audit':md5.hexdigest(),
           'sha256_after_audit':sha.hexdigest(),'raw_bytes_unchanged':True,
           'category_totals_and_cross_tables_consistent':True,'original_labels_preserved':True,
           'actual_data_split_performed':False,'formal_gene_panel_selected':False,
           'model_training_performed':False,'raw_gene_regulatory_network_built':False}
    (OUT/'final-integrity.json').write_text(json.dumps(final,indent=2),encoding='utf-8')
    manifest_path=ROOT/'data/manifests/norman2019.json'
    manifest=json.loads(manifest_path.read_text(encoding='utf-8'))
    manifest['download_status']='downloaded_checksum_verified_and_readonly_audited'
    manifest['local_file_audit']={'n_obs':structure['n_obs'],'n_vars':structure['n_vars'],
        'obs_columns':structure['obs_columns'],'var_columns':structure['var_columns'],
        'control_counts':{'explicit_NegCtrl':control['n_explicit_NegCtrl'],'no_reads_found':control['n_no_reads_found'],
                          'primary_NegCtrl0_candidates':control['n_primary_NegCtrl0_candidates'],
                          'expanded_candidates_excluding_author_exception':control['n_reliable_NegCtrl_candidates']},
        'single_target_counts':{'cells':labels['categories_from_guide_id']['single_gene'],'targets':len(targets)},
        'combination_counts':{'cells':labels['categories_from_guide_id']['combination'],'conditions':labels['n_combination_conditions']},
        'batch_values':sorted(int(x) for x in obs.gemgroup.unique()),
        'matrix_encoding':'csc_matrix','expression_scale':'nonnegative integer-valued float32, count-like; X matches provided ncounts/ngenes',
        'report_directory':'reports/data-audit','raw_post_audit_checksum_unchanged':True}
    manifest['pending']=['Final QC thresholds and control sensitivity policy approval',
        'Review historical target aliases and RHOXF2/RHOXF2B guide ambiguity before splitting',
        'Independent biological replicate identities are not available in this h5ad',
        'Gene panel, target-based split, preprocessing and models have not been implemented']
    manifest_path.write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(final,indent=2))


if __name__=='__main__':
    main()
