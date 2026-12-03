"""Validate real signed graphs, replay selected subsamples and prove input isolation."""
import hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd,h5py
from scipy import sparse
from anndata.io import read_elem,sparse_dataset
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from perturbgraph.graphs.coexpression import stratified_correlation,top_neighbors,edge_indices,stratified_subsample


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        while b:=f.read(4*1024*1024):h.update(b)
    return h.hexdigest()


def main():
    p=ROOT/'data/processed/norman2019-v1';out=p/'graphs';r=ROOT/'reports/stage4'
    meta=json.loads((out/'graph_metadata.json').read_text());cfg=meta['config']
    nodes=pd.read_csv(out/'gene_nodes.tsv',sep='\t');panel=pd.read_csv(p/'gene-panel.tsv',sep='\t',index_col=0)
    assert len(nodes)==2000 and np.array_equal(nodes.gene_id,panel.index) and np.array_equal(nodes.node_index,np.arange(2000))
    assert nodes.gene_id.is_unique and not nodes.isna().any().any()
    ids=pd.read_csv(ROOT/'reports/stage2/HVG-fit-control-ids.tsv',sep='\t').iloc[:,0].astype(str).to_numpy()
    assert ids.tolist()==meta['input_control_ids']
    with h5py.File(p/'cells-panel.h5ad','r') as f:obs=read_elem(f['obs']).loc[ids]
    assert obs.role.eq('control').all() and obs.split.eq('train').all()
    with h5py.File(ROOT/meta['control_source'],'r') as f:
        raw_obs,var=read_elem(f['obs']),read_elem(f['var']);assert np.array_equal(raw_obs.index.astype(str),ids)
        x=sparse_dataset(f['X'])[:,pd.Index(var.ensembl_id).get_indexer(panel.index)].toarray().astype(float)
    strata=(obs.gemgroup.astype(str)+'|'+obs.control_type.astype(str)).to_numpy()
    zero=nodes.symbol_standard.isin(['FOXF1','HOXA13','MAP2K6','PTPN13']).to_numpy();assert zero.sum()==4
    results={}
    for method in ['pearson','spearman']:
        edges=pd.read_csv(out/(method+'_edges.tsv'),sep='\t');graph=sparse.load_npz(out/('graph_'+method+'.npz'))
        assert graph.shape==(2000,2000) and np.isfinite(graph.data).all()
        assert (graph-graph.T).nnz==0 and np.all(graph.diagonal()==0)
        assert graph.nnz==2*len(edges) and not edges[['source_index','target_index']].duplicated().any()
        i=edges.source_index.to_numpy();j=edges.target_index.to_numpy();assert np.all(i<j)
        assert np.array_equal(edges.source_gene,nodes.gene_id.to_numpy()[i]) and np.array_equal(edges.target_gene,nodes.gene_id.to_numpy()[j])
        assert np.allclose(edges.absolute_weight,np.abs(edges.correlation),rtol=0,atol=1e-15)
        assert np.array_equal(edges.sign,np.sign(edges.correlation))
        assert np.array_equal(edges.edge_type,np.where(edges.sign>0,'positive_coexpression','negative_coexpression'))
        np.testing.assert_allclose(np.asarray(graph[i,j]).ravel(),edges.correlation,rtol=0,atol=2e-15)
        assert graph[zero].nnz==0 and graph[:,zero].nnz==0
        corr,valid,_=stratified_correlation(x,strata,method,cfg['variance_epsilon'])
        np.testing.assert_allclose(corr[i,j],edges.correlation,rtol=0,atol=2e-15)
        eligible=nodes[method+'_eligible'].to_numpy()
        selected=meta['methods'][method];candidate=pd.read_csv(r/'candidate-edges'/(selected['candidate']+'.tsv'),sep='\t')
        settings=selected['statistics'];ci,cj=edge_indices(top_neighbors(corr,eligible,16,cfg['minimum_absolute_correlation']),settings['k'],settings['strategy'])
        np.testing.assert_array_equal(ci,candidate.source_index);np.testing.assert_array_equal(cj,candidate.target_index)
        # Replay all subsamples for the two chosen configurations, not just a small toy.
        counts=np.zeros(len(ci));same=np.zeros(len(ci));rng=np.random.default_rng(cfg['seed'])
        for repeat in range(cfg['stability_repeats']):
            ix=stratified_subsample(strata,cfg['subsample_fraction'],rng)
            boot,bvalid,_=stratified_correlation(x[ix],strata[ix],method,cfg['variance_epsilon'])
            bi,bj=edge_indices(top_neighbors(boot,eligible&bvalid,16,cfg['minimum_absolute_correlation']),settings['k'],settings['strategy'])
            counts+=np.isin(ci*2000+cj,bi*2000+bj);same+=np.sign(boot[ci,cj])==np.sign(corr[ci,cj])
        freq=counts/cfg['stability_repeats'];sign=same/cfg['stability_repeats']
        np.testing.assert_allclose(freq,candidate.selection_frequency,atol=1e-15,rtol=0)
        keep=(freq>=cfg['minimum_edge_selection_frequency'])&(sign>=cfg['minimum_sign_agreement'])
        np.testing.assert_array_equal(ci[keep],i);np.testing.assert_array_equal(cj[keep],j)
        results[method]={'n_edges':len(edges),'n_negative':int((edges.sign<0).sum()),'max_weight_difference':float(np.abs(corr[i,j]-edges.correlation).max()) if len(i) else 0,
                         'same_seed_full_selected_graph_reproduced':True}
        print('VALIDATED',method,len(edges),flush=True)
    before=json.loads((r/'legacy-input-sha256.json').read_text())
    assert all(sha(ROOT/name)==digest for name,digest in before.items())
    assert not meta['response_arrays_decoded'] and not meta['perturbation_cells_used'] and not meta['validation_or_test_controls_used']
    result={'status':'passed','n_nodes':2000,'node_order_matches_stage2':True,'signed_symmetric_finite_loopless_duplicate_free':True,
            'correlations_recomputed_from_training_controls':True,'same_seed_full_selected_graph_reproduced':True,
            'four_zero_targets_isolated':True,'legacy_stage2_stage3_bytes_unchanged':True,'methods':results}
    (r/'validation.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    with threadpool_limits(limits=4):main()
