"""Build frozen stage-2 datasets; does not train models or infer gene graphs."""
import hashlib,json,sys,time
from pathlib import Path
import h5py,numpy as np,pandas as pd,anndata as ad,scanpy as sc,psutil
from anndata.io import read_elem
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from perturbgraph.preprocessing import normalize_log_counts,target_split,hierarchical_mean,read_csc_columns


def save(path,obj):
    path.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def main():
    start=time.monotonic();cfg=json.loads((ROOT/'configs/stage2.json').read_text())
    out=ROOT/'data/processed/norman2019-v1';inter=ROOT/'data/interim/stage2';report=ROOT/'reports/stage2'
    for p in [out,inter,report]:p.mkdir(parents=True,exist_ok=True)
    raw=ROOT/'data/raw/NormanWeissman2019_filtered.h5ad';md5=hashlib.md5()
    with raw.open('rb') as f:
        while block:=f.read(4*1024*1024):md5.update(block)
    assert md5.hexdigest()=='c870e6967d91c017d9da827bab183cd6'
    raw_stat=raw.stat()
    with h5py.File(raw,'r') as f:obs,var=read_elem(f['obs']),read_elem(f['var'])
    # Global gene totals include held-out perturbations: keep them only in raw/audit,
    # never in model-facing panel metadata or selection inputs.
    var=var.drop(columns=['ncounts','ncells'],errors='ignore')
    audit=pd.read_csv(ROOT/'data/interim/norman2019-audit/cell-label-qc.tsv.gz',sep='\t',index_col=0,keep_default_na=False)
    assert audit.index.astype(str).equals(obs.index.astype(str))
    var['symbol_raw']=var.index.astype(str);var['symbol_standard']=var.symbol_raw
    var['ensembl_id']=var.ensemble_id.astype(str)
    var['mapping_basis']='dataset stable Ensembl ID; original annotation symbol retained'
    official=json.loads((ROOT/'reports/evidence/stage2-ensembl-mapping.json').read_text())
    aliases={'C19orf26':('CBARP','CBARP'),'C3orf72':('FOXL2NB','FOXL2NB'),'KIAA1804':('RP5-862P8.2','MAP3K21')}
    for old,(stored,standard) in aliases.items():
        record=official[stored]['record'];assert record['id']==var.loc[stored,'ensembl_id'] and record['display_name']==standard
        var.loc[stored,'symbol_standard']=standard
        var.loc[stored,'mapping_basis']='original author alias + official Ensembl ID lookup + NCBI alias evidence'
    mapping=[]
    for target in sorted(audit.loc[audit.category.eq('single_gene'),'targets'].unique()):
        stored,standard=aliases.get(target,(target,target))
        ambiguous=target=='RHOXF2'
        good=stored in var.index and not ambiguous
        mapping.append({'target_raw':target,'symbol_raw':stored,'target_standard':standard,
            'ensembl_id':var.loc[stored,'ensembl_id'] if stored in var.index else '',
            'status':'ambiguous_excluded' if ambiguous else ('mapped' if good else 'unmapped_excluded'),
            'basis':'author reports RHOXF2/RHOXF2B targeting ambiguity' if ambiguous else (var.loc[stored,'mapping_basis'] if good else 'missing')})
    mapping=pd.DataFrame(mapping);mapping.to_csv(report/'target-mapping.tsv',sep='\t',index=False)
    lookup=mapping.set_index('target_raw')
    meta=obs.copy();meta['cell_id_raw']=obs.index.astype(str);meta['perturbation_raw']=obs.perturbation.astype(str)
    meta['guide_id_raw']=obs.guide_id.astype(str);meta['category']=audit.category.to_numpy()
    meta['target_raw']=audit.targets.to_numpy();meta['target_standard']=meta.target_raw.map(lookup.target_standard).fillna('')
    meta['target_ensembl_id']=meta.target_raw.map(lookup.ensembl_id).fillna('')
    meta['control_type']=meta.guide_id_raw.str.split(';').str[0]
    q=(obs.good_coverage & obs.number_of_cells.eq(1) & obs.ncounts.ge(cfg['min_RNA_counts']) & obs.ngenes.ge(cfg['min_detected_genes']) & obs.percent_mito.le(cfg['max_mito_percent']))
    meta['qc_pass']=q
    meta['exclusion_reason']=np.select([~obs.good_coverage,~obs.number_of_cells.eq(1),obs.ncounts.lt(cfg['min_RNA_counts']),obs.ngenes.lt(cfg['min_detected_genes']),obs.percent_mito.gt(cfg['max_mito_percent'])],['guide_coverage','author_multiplet_flag','low_RNA','low_genes','mito_over_20'],default='')
    target_ok=meta.target_raw.map(lookup.status).eq('mapped')
    singles=q & meta.category.eq('single_gene') & target_ok
    counts=meta.loc[singles].groupby('target_ensembl_id').size()
    eligible=counts[counts.ge(cfg['min_target_cells'])].index
    singles &= meta.target_ensembl_id.isin(eligible)
    controls=q & meta.category.eq('NegCtrl') & meta.control_type.isin(cfg['control_main'])
    # Freeze target split before any expression-based feature fitting.
    split=target_split(eligible,cfg['seed']);meta['split']=meta.target_ensembl_id.map(split).fillna('excluded')
    meta.loc[~singles,'split']='excluded'
    rng=np.random.default_rng(cfg['seed'])
    for _,group in meta.loc[controls].groupby(['control_type','gemgroup'],observed=True,sort=True):
        positions=rng.permutation(group.index.to_numpy());a=round(.7*len(positions));b=round(.15*len(positions))
        for label,ids in [('train',positions[:a]),('validation',positions[a:a+b]),('test',positions[a+b:])]:meta.loc[ids,'split']=label
    meta['role']=np.select([controls,singles],['control','perturbation'],default='excluded')
    meta.to_csv(inter/'all-cell-decisions.tsv.gz',sep='\t',compression='gzip')
    meta.loc[meta.role.ne('excluded')].to_csv(report/'cell-split-manifest.tsv.gz',sep='\t',compression='gzip')
    target_manifest=mapping[mapping.ensembl_id.isin(eligible)].copy();target_manifest['split']=target_manifest.ensembl_id.map(split)
    target_manifest['n_cells_after_qc']=target_manifest.ensembl_id.map(counts)
    target_manifest.to_csv(out/'target-splits.tsv',sep='\t',index=False);target_manifest.to_csv(report/'target-splits.tsv',sep='\t',index=False)
    print('FROZEN_SPLITS',target_manifest.groupby('split').size().to_dict(),flush=True)
    # Read all measured genes ONLY for training-role controls; chunks stay sparse.
    fit_mask=(meta.role.eq('control') & meta.split.eq('train')).to_numpy()
    parts=[]
    with h5py.File(raw,'r') as f:
        for lo in range(0,len(var),64):parts.append(read_csc_columns(f,np.arange(lo,min(lo+64,len(var))),fit_mask))
    ctrl_counts=sparse.hstack(parts,format='csc');del parts
    fit=ad.AnnData(normalize_log_counts(ctrl_counts,obs.ncounts.to_numpy()[fit_mask]),var=var.copy())
    detection=np.asarray((ctrl_counts>0).sum(axis=0)).ravel();del ctrl_counts
    sc.pp.highly_variable_genes(fit,flavor='seurat',n_top_genes=None,inplace=True)
    ranked=fit.var.copy();ranked['training_control_detected_cells']=detection
    eligible_hvg=(detection>=max(3,int(np.ceil(cfg['min_HVG_detection_fraction']*fit.n_obs)))) & ~ranked.symbol_raw.str.upper().str.startswith('MT-').to_numpy() & np.isfinite(ranked.dispersions_norm.to_numpy())
    forced=ranked.ensembl_id.isin(eligible).to_numpy();forced_positions=np.flatnonzero(forced)
    rank=np.flatnonzero(eligible_hvg & ~forced)
    rank=sorted(rank,key=lambda i:(-float(ranked.iloc[i].dispersions_norm),str(ranked.iloc[i].ensembl_id)))
    panel=np.sort(np.r_[forced_positions,rank[:max(0,cfg['panel_size_max']-len(forced_positions))]])
    assert len(panel)>=1000
    panelvar=ranked.iloc[panel].copy();panelvar['selection_reason']=np.where(panelvar.ensembl_id.isin(eligible),'forced_eligible_target','training_control_HVG')
    panelvar['hvg_score_defined']=np.isfinite(panelvar[['dispersions','dispersions_norm']].to_numpy()).all(axis=1)
    panelvar['hvg_score_status']=np.where(panelvar.hvg_score_defined,'defined','undefined_control_dispersion_forced_target')
    panelvar.index=panelvar.ensembl_id.to_numpy();panelvar.index.name='gene_id'
    panelvar.to_csv(out/'gene-panel.tsv',sep='\t');panelvar.to_csv(report/'gene-panel.tsv',sep='\t')
    fit.obs_names=meta.index[fit_mask].astype(str);pd.Series(fit.obs_names,name='fit_control_cell_id').to_csv(report/'HVG-fit-control-ids.tsv',sep='\t',index=False)
    fit.uns['expression_scale']='log1p full-library normalize_total 10000; training controls only'
    fit.write_h5ad(inter/'HVG-training-controls-fullgenes.h5ad',compression='gzip')
    del fit
    keep=(singles|controls).to_numpy();kept=meta.loc[keep].copy()
    with h5py.File(raw,'r') as f:raw_panel=read_csc_columns(f,panel,keep)
    transformed=normalize_log_counts(raw_panel,obs.ncounts.to_numpy()[keep])
    processed=ad.AnnData(transformed,obs=kept.copy(),var=panelvar.copy())
    processed.layers['counts']=raw_panel
    processed.uns.update({'expression_scale':'log1p(10000 * raw_UMI / full_33694_gene_library_size)',
        'seed':cfg['seed'],'HVG_fit_source':'train-role controls only','control_main':'equal NegCtrl0/10/11 per split and gemgroup',
        'control_sensitivity':'NegCtrl0 only','raw_md5':md5.hexdigest()})
    processed.write_h5ad(out/'cells-panel.h5ad',compression='gzip')
    # Group means are small dense summaries, not a dense cell expression matrix.
    group_rows=[];means=[];responses=[];sensitivity=[];group_controls=[];missing=[]
    ctrl_lookup={}
    for key,group in kept.loc[kept.role.eq('control')].groupby(['split','gemgroup','control_type'],observed=True,sort=True):
        ix=kept.index.get_indexer(group.index)
        if len(ix)>=cfg['min_group_cells']:ctrl_lookup[key]=(np.asarray(transformed[ix].mean(axis=0,dtype=np.float64)).ravel(),len(ix))
    for (target,guide,gem,label),group in kept.loc[kept.role.eq('perturbation')].groupby(['target_ensembl_id','guide_id_raw','gemgroup','split'],observed=True,sort=True):
        keys=[(label,gem,kind) for kind in cfg['control_main']]
        if len(group)<cfg['min_group_cells'] or not all(k in ctrl_lookup for k in keys):
            missing.append({'target':target,'guide_id':guide,'gemgroup':int(gem),'split':label,'n_cells':len(group),'reason':'insufficient matched perturbation/control group'});continue
        ix=kept.index.get_indexer(group.index);mean=np.asarray(transformed[ix].mean(axis=0,dtype=np.float64)).ravel()
        base=np.mean([ctrl_lookup[k][0] for k in keys],axis=0)
        primary=ctrl_lookup[(label,gem,'NegCtrl0_NegCtrl0')][0]
        group_rows.append({'target_id':target,'target_standard':group.target_standard.iloc[0],'guide_id':guide,'gemgroup':int(gem),'split':label,'n_cells':len(group),'n_control_cells':sum(ctrl_lookup[k][1] for k in keys)})
        means.append(mean);group_controls.append(base);responses.append(mean-base);sensitivity.append(mean-primary)
    gm=pd.DataFrame(group_rows);gm.to_csv(out/'guide-gemgroup-metadata.tsv',sep='\t',index=False)
    delta=np.asarray(responses);sens=np.asarray(sensitivity)
    np.savez_compressed(out/'guide-gemgroup-responses.npz',mean_log_expression=np.asarray(means,dtype=np.float32),control_mean_log_expression=np.asarray(group_controls,dtype=np.float32),delta=delta.astype(np.float32),delta_NegCtrl0=sens.astype(np.float32),gene_ids=panelvar.index.to_numpy(dtype=str))
    target_rows=[];deltas=[];sensitivities=[];baselines=[]
    for target,group in gm.groupby('target_id',sort=True):
        ix=group.index.to_numpy();deltas.append(hierarchical_mean(delta[ix],group));sensitivities.append(hierarchical_mean(sens[ix],group));baselines.append(hierarchical_mean(np.asarray(group_controls)[ix],group))
        target_rows.append({'target_id':target,'target_standard':group.target_standard.iloc[0],'split':group.split.iloc[0],'n_guides':group.guide_id.nunique(),'n_matched_groups':len(group),'n_cells_matched':int(group.n_cells.sum())})
    tm=pd.DataFrame(target_rows);tm.to_csv(out/'response-targets.tsv',sep='\t',index=False)
    np.savez_compressed(out/'target-responses.npz',delta=np.asarray(deltas,dtype=np.float32),delta_NegCtrl0=np.asarray(sensitivities,dtype=np.float32),control_state=np.asarray(baselines,dtype=np.float32),gene_ids=panelvar.index.to_numpy(dtype=str),target_ids=tm.target_id.to_numpy(dtype=str),splits=tm.split.to_numpy(dtype=str))
    pd.DataFrame(missing).to_csv(report/'unmatched-groups.tsv',sep='\t',index=False)
    comparison=np.asarray(deltas)-np.asarray(sensitivities)
    summary={'status':'built_pending_validation','input_shape':[len(obs),len(var)],'processed_shape':list(processed.shape),'n_targets':len(target_manifest),
        'target_split_counts':{k:int(v) for k,v in target_manifest.groupby('split').size().items()},
        'cell_role_counts':{k:int(v) for k,v in kept.groupby('role').size().items()},'n_train_fit_controls':int(fit_mask.sum()),
        'n_forced_targets':int(forced.sum()),'n_HVG_candidates':int(eligible_hvg.sum()),'n_response_groups':len(gm),'n_response_targets':len(tm),'n_unmatched_groups':len(missing),
        'control_definition_delta_mean_absolute_difference':float(np.abs(comparison).mean()),'control_definition_delta_max_absolute_difference':float(np.abs(comparison).max()),
        'raw_md5':md5.hexdigest(),'elapsed_seconds':round(time.monotonic()-start,2),'peak_process_working_set_mib':round(psutil.Process().memory_info().peak_wset/2**20,2),
        'HVG_uses_test_perturbation_expression':False,'model_training_performed':False,'graph_built':False}
    kept.groupby(['role','split','gemgroup','control_type'],observed=True).size().rename('n_cells').reset_index().to_csv(inter/'role-split-gemgroup.tsv',sep='\t',index=False)
    # Keep only compact control count table in reports.
    kept.loc[kept.role.eq('control')].groupby(['control_type','split','gemgroup'],observed=True).size().rename('n_cells').reset_index().to_csv(report/'control-split-gemgroup.tsv',sep='\t',index=False)
    audit_counts=meta.groupby(['category','qc_pass','exclusion_reason'],observed=True,dropna=False).size().rename('n_cells').reset_index();audit_counts.to_csv(report/'QC-decisions-summary.tsv',sep='\t',index=False)
    assert raw.stat().st_mtime_ns==raw_stat.st_mtime_ns
    save(report/'summary.json',summary);save(out/'preprocessing-manifest.json',{'config':cfg,'summary':summary,'target_split':split,'gene_order':panelvar.index.tolist()})
    print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main()
