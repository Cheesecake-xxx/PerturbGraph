"""Build signed control-only association graphs, without learning any predictor."""
import hashlib,json,sys,time
from pathlib import Path
import numpy as np,pandas as pd,h5py,psutil
from anndata.io import read_elem,sparse_dataset
from scipy import sparse
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from perturbgraph.graphs.coexpression import stratified_correlation,top_neighbors,edge_indices,adjacency,graph_statistics,stratified_subsample,graph_selection_score


def save(path,obj):path.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        while b:=f.read(4*1024*1024):h.update(b)
    return h.hexdigest()


def keys(i,j,n):return i*n+j


def jaccard(a,b):
    union=len(np.union1d(a,b));return float(len(np.intersect1d(a,b))/union) if union else None


def main():
    started=time.monotonic();cfg=json.loads((ROOT/'configs/stage4.json').read_text())
    p=ROOT/'data/processed/norman2019-v1';out=p/'graphs';r=ROOT/'reports/stage4';inter=ROOT/'data/interim/stage4'
    for folder in [out,r,inter,r/'candidate-edges']:folder.mkdir(parents=True,exist_ok=True)
    # Inventory frozen historical data, reports, models and configurations. Hashes
    # inspect bytes only; response arrays/model predictions are not used numerically.
    legacy=[]
    for folder in [p,ROOT/'reports/stage2',ROOT/'reports/stage3',ROOT/'artifacts/stage3']:
        legacy.extend(f for f in folder.rglob('*') if f.is_file() and out not in f.parents)
    legacy+=list((ROOT/'configs').glob('stage[23].json'))
    before={f.relative_to(ROOT).as_posix():sha(f) for f in legacy}
    expected=json.loads((ROOT/'reports/stage2/artifact-sha256.json').read_text())
    for name,digest in expected.items():assert sha(ROOT/name)==digest
    expected3=json.loads((ROOT/'reports/stage3/artifact-sha256.json').read_text())
    for name,digest in expected3.items():assert sha(ROOT/name)==digest
    save(r/'legacy-input-sha256.json',before)
    panel=pd.read_csv(p/'gene-panel.tsv',sep='\t',index_col=0);n=len(panel);assert n==2000
    ids=pd.read_csv(ROOT/'reports/stage2/HVG-fit-control-ids.tsv',sep='\t').iloc[:,0].astype(str).to_numpy()
    with h5py.File(p/'cells-panel.h5ad','r') as f:meta=read_elem(f['obs']).loc[ids].copy()
    assert meta.role.eq('control').all() and meta.split.eq('train').all() and len(ids)==5090
    source=ROOT/'data/interim/stage2/HVG-training-controls-fullgenes.h5ad'
    with h5py.File(source,'r') as f:
        obs,var=read_elem(f['obs']),read_elem(f['var']);assert np.array_equal(obs.index.astype(str),ids)
        loc=pd.Index(var.ensembl_id).get_indexer(panel.index);assert np.all(loc>=0)
        control=sparse_dataset(f['X'])[:,loc].tocsr()
    assert control.shape==(5090,2000) and np.isfinite(control.data).all()
    # Only this bounded 5090x2000 control panel is dense (~77.7 MiB float64).
    assert np.prod(control.shape)*8<256*2**20
    x=control.toarray().astype(np.float64);del control
    gem=meta.gemgroup.to_numpy();strata=(meta.gemgroup.astype(str)+'|'+meta.control_type.astype(str)).to_numpy()
    gemstats=meta.groupby(['gemgroup','control_type'],observed=True).agg(n_cells=('role','size'),median_RNA_counts=('ncounts','median'),median_mito_percent=('percent_mito','median')).reset_index()
    gemstats.to_csv(r/'control-strata.tsv',sep='\t',index=False)
    detected=(x>0).sum(axis=0);mean=x.mean(axis=0);variance=x.var(axis=0)
    gemmeans=np.array([x[gem==g].mean(axis=0) for g in sorted(set(gem))])
    detected_groups=np.sum([np.any(x[gem==g]>0,axis=0) for g in sorted(set(gem))],axis=0)
    ss_total=np.sum((x-mean)**2,axis=0);between=np.sum([np.sum(gem==g)*(gemmeans[k]-mean)**2 for k,g in enumerate(sorted(set(gem)))],axis=0)
    eta=np.divide(between,ss_total,out=np.zeros(n),where=ss_total>0)
    nodes=pd.DataFrame({'node_index':np.arange(n),'gene_id':panel.index,'symbol_raw':panel.symbol_raw.to_numpy(),
        'symbol_standard':panel.symbol_standard.to_numpy(),'mean_log_expression':mean,'variance_log_expression':variance,
        'detected_cells':detected,'detection_rate':detected/len(x),'detected_gemgroups':detected_groups,'gemgroup_between_variance_fraction':eta})
    pd.DataFrame(gemmeans,index=sorted(set(gem)),columns=panel.index).to_csv(r/'gemgroup-gene-means.tsv',sep='\t')
    correlations={};eligibility={};candidates={};diagnostics=[]
    rng=np.random.default_rng(cfg['seed']);pair_i=rng.integers(0,n,100000);pair_j=rng.integers(0,n,100000);pair_ok=pair_i!=pair_j;pair_i,pair_j=pair_i[pair_ok],pair_j[pair_ok]
    for method in ['pearson','spearman']:
        corr,valid,within_variance=stratified_correlation(x,strata,method,cfg['variance_epsilon'])
        correlations[method]=corr
        eligible=(detected>=cfg['minimum_detected_cells'])&(detected_groups>=cfg['minimum_detected_gemgroups'])&valid
        eligibility[method]=eligible;nodes[method+'_eligible']=eligible;nodes[method+'_adjusted_variance']=within_variance
        neighbors=top_neighbors(corr,eligible,max(cfg['k_values']),cfg['minimum_absolute_correlation'])
        for k in cfg['k_values']:
            for strategy in cfg['strategies']:
                i,j=edge_indices(neighbors,k,strategy);name=f'{method}-k{k}-{strategy}'
                candidates[name]={'method':method,'k':k,'strategy':strategy,'i':i,'j':j,'weights':corr[i,j],
                    'selected':np.zeros(len(i),dtype=int),'sign_agree':np.zeros(len(i),dtype=int)}
        # Compare pooled, gemgroup-centered, and gemgroup x control-centered.
        raw,_,_=stratified_correlation(x,np.zeros(len(x)),method)
        gemcorr,_,_=stratified_correlation(x,gem,method)
        diag={'method':method,'pair_sample_size':len(pair_i),
            'mean_abs_raw_to_gem_change':float(np.abs(raw[pair_i,pair_j]-gemcorr[pair_i,pair_j]).mean()),
            'mean_abs_raw_to_primary_change':float(np.abs(raw[pair_i,pair_j]-corr[pair_i,pair_j]).mean()),
            'p95_abs_raw_to_primary_change':float(np.quantile(np.abs(raw[pair_i,pair_j]-corr[pair_i,pair_j]),.95))}
        raw_i,raw_j=edge_indices(top_neighbors(raw,eligible,12,cfg['minimum_absolute_correlation']),12,'union')
        primary_i,primary_j=edge_indices(neighbors,12,'union')
        diag['raw_primary_k12_union_jaccard']=jaccard(keys(raw_i,raw_j,n),keys(primary_i,primary_j,n));diagnostics.append(diag)
        del raw,gemcorr
        print('BUILT_FULL',method,'eligible',int(eligible.sum()),flush=True)
    save(r/'gemgroup-adjustment.json',{'sampled_pair_comparisons':diagnostics,'between_gemgroup_fraction_median':float(np.median(eta[variance>0])),
        'between_gemgroup_fraction_p95':float(np.quantile(eta[variance>0],.95)),'n_genes_eta_over_0_05':int((eta>.05).sum())})
    np.savez_compressed(inter/'correlations.npz',**correlations,gene_ids=panel.index.to_numpy(dtype=str))
    # Refit ranks/centers on each stratified 80% subsample. Frequencies describe
    # sensitivity, not independent biological replication or confidence intervals.
    sampling_rng=np.random.default_rng(cfg['seed']);sampling_hashes=[]
    for repeat in range(cfg['stability_repeats']):
        ix=stratified_subsample(strata,cfg['subsample_fraction'],sampling_rng)
        sampling_hashes.append(hashlib.sha256(ix.tobytes()).hexdigest())
        for method in correlations:
            boot,valid,_=stratified_correlation(x[ix],strata[ix],method,cfg['variance_epsilon'])
            neighbors=top_neighbors(boot,eligibility[method]&valid,16,cfg['minimum_absolute_correlation'])
            for name,candidate in candidates.items():
                if candidate['method']!=method:continue
                i,j=candidate['i'],candidate['j'];bi,bj=edge_indices(neighbors,candidate['k'],candidate['strategy'])
                candidate['selected']+=np.isin(keys(i,j,n),keys(bi,bj,n))
                candidate['sign_agree']+=np.sign(boot[i,j])==np.sign(candidate['weights'])
            del boot
        print('STABILITY',repeat+1,'/',cfg['stability_repeats'],flush=True)
    comparisons=[];selection=[]
    for name,candidate in candidates.items():
        method=candidate['method'];i,j,w=candidate['i'],candidate['j'],candidate['weights']
        freq=candidate['selected']/cfg['stability_repeats'];sign=candidate['sign_agree']/cfg['stability_repeats']
        stable=(freq>=cfg['minimum_edge_selection_frequency'])&(sign>=cfg['minimum_sign_agreement'])
        candidate.update(frequency=freq,sign_agreement=sign,stable=stable)
        edge_frame=pd.DataFrame({'source_index':i,'target_index':j,'correlation':w,'selection_frequency':freq,'sign_agreement':sign,'stable':stable})
        edge_frame.to_csv(r/'candidate-edges'/(name+'.tsv'),sep='\t',index=False)
        for label,mask in [('topk',np.ones(len(i),dtype=bool)),('stable',stable)]:
            stats=graph_statistics(n,i[mask],j[mask],w[mask],eligibility[method]);stats.update(method=method,k=candidate['k'],strategy=candidate['strategy'],stage=label,
                median_selection_frequency=float(np.median(freq[mask])) if mask.any() else 0.,stable_edge_fraction=float(stable.mean()) if len(stable) else 0.)
            comparisons.append(stats)
            if label=='stable':selection.append((stats,name))
    pd.DataFrame(comparisons).to_csv(r/'topk-comparison.tsv',sep='\t',index=False)
    chosen={method:max([(stats,name) for stats,name in selection if stats['method']==method],key=lambda pair:graph_selection_score(pair[0])) for method in correlations}
    main_stats,main_name=max([pair for pair in chosen.values()],key=lambda pair:graph_selection_score(pair[0]))
    main_method=main_stats['method'];final_summaries={}
    for method,(stats,name) in chosen.items():
        candidate=candidates[name];mask=candidate['stable'];i,j,w=candidate['i'][mask],candidate['j'][mask],candidate['weights'][mask]
        edges=pd.DataFrame({'source_gene':panel.index.to_numpy()[i],'target_gene':panel.index.to_numpy()[j],
            'correlation':w,'absolute_weight':np.abs(w),'sign':np.where(w>0,1,-1),'edge_type':np.where(w>0,'positive_coexpression','negative_coexpression'),
            'source_index':i,'target_index':j,'source_symbol':panel.symbol_standard.to_numpy()[i],
            'target_symbol':panel.symbol_standard.to_numpy()[j],'selection_frequency':candidate['frequency'][mask],
            'sign_agreement':candidate['sign_agreement'][mask]})
        edges.to_csv(out/(method+'_edges.tsv'),sep='\t',index=False)
        matrix=adjacency(n,i,j,w);sparse.save_npz(out/('graph_'+method+'.npz'),matrix)
        nodes[method+'_degree']=np.diff(matrix.indptr)
        final_summaries[method]={'candidate':name,'statistics':stats}
    nodes['isolation_reason']=np.select([detected==0,variance<=cfg['variance_epsilon'],detected<cfg['minimum_detected_cells'],detected_groups<cfg['minimum_detected_gemgroups']],
        ['no_expression_in_training_controls','zero_variance','insufficient_detection','insufficient_gemgroup_support'],default='eligible_or_pruned_by_correlation_topk_stability')
    nodes.to_csv(out/'gene_nodes.tsv',sep='\t',index=False)
    nodes.loc[(nodes.pearson_degree==0)|(nodes.spearman_degree==0)].to_csv(r/'isolated-nodes.tsv',sep='\t',index=False)
    # Per-gemgroup network comparisons use only controls, centering within type.
    gem_edges={};gem_rows=[]
    for group in sorted(set(gem)):
        for method in correlations:
            ix=np.flatnonzero(gem==group);c,valid,_=stratified_correlation(x[ix],meta.control_type.to_numpy()[ix],method,cfg['variance_epsilon'])
            i,j=edge_indices(top_neighbors(c,eligibility[method]&valid,12,cfg['minimum_absolute_correlation']),12,'union')
            edge_ids=keys(i,j,n);gem_edges[(method,int(group))]=edge_ids
            candidate=candidates[f'{method}-k12-union'];full_ids=keys(candidate['i'],candidate['j'],n)
            gem_rows.append({'method':method,'gemgroup':int(group),'n_cells':len(ix),'n_edges':len(i),'jaccard_to_full_candidate':jaccard(edge_ids,full_ids)})
    pd.DataFrame(gem_rows).to_csv(r/'per-gemgroup-networks.tsv',sep='\t',index=False)
    pairs=[]
    for method in correlations:
        for a in range(1,9):
            for b in range(a+1,9):pairs.append({'method':method,'gemgroup_a':a,'gemgroup_b':b,'edge_jaccard':jaccard(gem_edges[(method,a)],gem_edges[(method,b)])})
    pd.DataFrame(pairs).to_csv(r/'gemgroup-pairwise-jaccard.tsv',sep='\t',index=False)
    # A small independent-column permutation diagnostic is not an edgewise p-value.
    null_rng=np.random.default_rng(cfg['seed']+999);null_rows=[]
    for repeat in range(cfg['null_permutations']):
        null=np.empty_like(x)
        for s in np.unique(strata):
            ix=np.flatnonzero(strata==s);block=x[ix];null[ix]=np.take_along_axis(block,np.argsort(null_rng.random(block.shape),axis=0),axis=0)
        for method in correlations:
            c,valid,_=stratified_correlation(null,strata,method,cfg['variance_epsilon'])
            eligible=eligibility[method]&valid;i,j=np.triu_indices(n,1);keep=eligible[i]&eligible[j];values=np.abs(c[i[keep],j[keep]])
            null_rows.append({'method':method,'repeat':repeat,'n_pairs_abs_ge_threshold':int((values>=cfg['minimum_absolute_correlation']).sum()),'maximum_abs_correlation':float(values.max())})
        print('NULL_DIAGNOSTIC',repeat+1,flush=True)
    pd.DataFrame(null_rows).to_csv(r/'permutation-null-diagnostic.tsv',sep='\t',index=False)
    # Determinism on the actual control matrix and full chosen graph configurations.
    reproducibility={}
    for method in correlations:
        repeated,_,_=stratified_correlation(x,strata,method,cfg['variance_epsilon'])
        diff=float(np.abs(repeated-correlations[method]).max());assert diff==0
        reproducibility[method+'_max_correlation_difference']=diff
    replay_rng=np.random.default_rng(cfg['seed'])
    assert sampling_hashes==[hashlib.sha256(stratified_subsample(strata,cfg['subsample_fraction'],replay_rng).tobytes()).hexdigest() for _ in range(cfg['stability_repeats'])]
    assert all(sha(ROOT/name)==digest for name,digest in before.items())
    metadata={'status':'built_pending_validation','graph_kind':'signed undirected control-only coexpression association, not causal regulation',
        'config':cfg,'n_nodes':n,'n_training_controls':len(ids),'control_source':str(source.relative_to(ROOT)),
        'input_control_ids':ids.tolist(),'input_control_sha256':sha(source),'panel_sha256':sha(p/'gene-panel.tsv'),
        'response_arrays_decoded':False,'perturbation_cells_used':False,'validation_or_test_controls_used':False,
        'methods':final_summaries,'main_graph':{'method':main_method,'candidate':main_name,'path':'graph_'+main_method+'.npz'},
        'statistical_scope':'12 stratified subsamples, not biological-replicate confidence intervals; 3 null diagnostics, no edgewise FDR claim',
        'reproducibility':reproducibility,'sampling_index_hashes':sampling_hashes,'legacy_inputs_unchanged':True,
        'elapsed_seconds':round(time.monotonic()-started,2),'peak_process_working_set_MiB':round(psutil.Process().memory_info().peak_wset/2**20,2)}
    save(out/'graph_metadata.json',metadata);save(r/'build-summary.json',metadata)
    print('GRAPH_BUILD_COMPLETE',json.dumps({'main':metadata['main_graph'],'methods':final_summaries,'elapsed_seconds':metadata['elapsed_seconds']}),flush=True)


if __name__=='__main__':
    with threadpool_limits(limits=4):main()
