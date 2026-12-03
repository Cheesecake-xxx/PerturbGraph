"""Validate real output artifacts, gene ordering, split isolation and response arithmetic."""
import hashlib,json
from pathlib import Path
import h5py,numpy as np,pandas as pd
from anndata.io import read_elem
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1];P=ROOT/'data/processed/norman2019-v1';R=ROOT/'reports/stage2'


def main():
    panel=pd.read_csv(P/'gene-panel.tsv',sep='\t',index_col=0)
    targets=pd.read_csv(P/'target-splits.tsv',sep='\t')
    gm=pd.read_csv(P/'guide-gemgroup-metadata.tsv',sep='\t');tm=pd.read_csv(P/'response-targets.tsv',sep='\t')
    responses=np.load(P/'target-responses.npz');groups=np.load(P/'guide-gemgroup-responses.npz')
    assert panel.index.is_unique and targets.ensembl_id.is_unique
    assert set(targets.ensembl_id)<=set(panel.index)
    assert 'RHOXF2' not in targets.target_raw.to_list()
    assert np.array_equal(responses['gene_ids'],panel.index.to_numpy())
    assert np.array_equal(responses['target_ids'],tm.target_id.to_numpy())
    assert np.array_equal(groups['gene_ids'],responses['gene_ids'])
    assert responses['delta'].shape==(len(tm),len(panel))
    assert set(tm.target_id)==set(targets.ensembl_id)
    np.testing.assert_allclose(groups['delta'],groups['mean_log_expression']-groups['control_mean_log_expression'],atol=2e-6)
    for array in list(responses.values())+list(groups.values()):
        if np.issubdtype(array.dtype,np.number):assert np.isfinite(array).all()
    with h5py.File(P/'cells-panel.h5ad','r') as f:
        obs=read_elem(f['obs']);var=read_elem(f['var'])
        assert not {'ncounts','ncells'} & set(var.columns), 'Global response-derived gene QC must not become model features'
        assert not var[['ensembl_id','symbol_raw','symbol_standard','selection_reason','hvg_score_defined']].isna().any().any()
        undefined=~var.hvg_score_defined
        assert var.loc[undefined,'selection_reason'].eq('forced_eligible_target').all()
        assert not var.loc[~undefined,['dispersions','dispersions_norm']].isna().any().any()
        assert np.array_equal(var.index.to_numpy(),panel.index.to_numpy())
        assert obs.index.is_unique and not obs.isna().any().any()
        assert obs.loc[obs.role.eq('perturbation')].groupby('target_ensembl_id').split.nunique().max()==1
        assigned=targets.set_index('ensembl_id').split
        for row in obs.loc[obs.role.eq('perturbation'),['target_ensembl_id','split']].drop_duplicates().itertuples(index=False):assert assigned[row[0]]==row[1]
        for key in ['X','layers/counts']:
            g=f[key];assert g.attrs['encoding-type'] in ['csc_matrix','csr_matrix']
            assert list(g.attrs['shape'])==[len(obs),len(panel)]
            for lo in range(0,len(g['data']),1000000):
                a=g['data'][lo:lo+1000000];assert np.isfinite(a).all() and np.all(a>=0)
                if key.endswith('counts'):assert np.all(a==np.floor(a))
        # Reconstruct selected values using full-library denominators.
        assert f['X'].attrs['encoding-type']=='csc_matrix'
        x=f['X'];c=f['layers/counts'];assert np.array_equal(x['indptr'][:],c['indptr'][:])
        for j in [0,len(panel)//2,len(panel)-1]:
            lo,hi=map(int,x['indptr'][j:j+2]);rows=x['indices'][lo:hi]
            np.testing.assert_array_equal(rows,c['indices'][lo:hi])
            expected=np.log1p(10000*c['data'][lo:hi].astype(float)/obs.ncounts.to_numpy()[rows])
            np.testing.assert_allclose(x['data'][lo:hi],expected,rtol=2e-6)
    fit_ids=pd.read_csv(R/'HVG-fit-control-ids.tsv',sep='\t').iloc[:,0]
    fit=obs.loc[fit_ids];assert fit.role.eq('control').all() and fit.split.eq('train').all()
    controls=pd.read_csv(R/'control-split-gemgroup.tsv',sep='\t')
    assert set(controls.control_type)=={'NegCtrl0_NegCtrl0','NegCtrl10_NegCtrl0','NegCtrl11_NegCtrl0'}
    assert controls.n_cells.min()>=5
    for i,row in tm.iterrows():
        where=np.flatnonzero(gm.target_id.to_numpy()==row.target_id)
        gids=gm.iloc[where].guide_id.to_numpy()
        guide_means=[groups['delta'][where[gids==g]].mean(axis=0,dtype=np.float64) for g in sorted(set(gids))]
        np.testing.assert_allclose(responses['delta'][i],np.mean(guide_means,axis=0),atol=2e-6)
    raw=ROOT/'data/raw/NormanWeissman2019_filtered.h5ad';md5=hashlib.md5()
    with h5py.File(raw,'r') as handle:raw_obs=read_elem(handle['obs'])
    np.testing.assert_array_equal(obs.guide_id_raw.astype(str),raw_obs.loc[obs.index,'guide_id'].astype(str))
    np.testing.assert_array_equal(obs.perturbation_raw.astype(str),raw_obs.loc[obs.index,'perturbation'].astype(str))
    with raw.open('rb') as handle:
        while block:=handle.read(4*1024*1024):md5.update(block)
    assert md5.hexdigest()=='c870e6967d91c017d9da827bab183cd6'
    result={'status':'passed','matrix_shape':[len(obs),len(panel)],'response_shape':list(responses['delta'].shape),
        'target_leakage':False,'HVG_fit_only_training_controls':True,'raw_md5_unchanged':True,
        'undefined_control_HVG_scores_for_forced_targets':int(undefined.sum()),
        'checks':['dimensions','gene_order','finite_nonnegative_expression','integer_counts','full_library_normalization',
                  'raw_label_preservation','gene_group_split','control_role_partition','equal_guide_aggregation','response_arithmetic']}
    (R/'validation.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result,indent=2))


if __name__=='__main__':main()
