import numpy as np
from perturbgraph.graphs.coexpression import stratified_correlation,top_neighbors,edge_indices,adjacency,stratified_subsample


def test_batch_centering_removes_artificial_between_group_association():
    # Within strata orthogonal columns, despite a shared large group offset.
    block=np.array([[-1,-1],[-1,1],[1,-1],[1,1]],dtype=float)
    x=np.vstack([block,block+100]);x=np.c_[x,np.zeros(8)]
    raw,_,_=stratified_correlation(x,np.zeros(8))
    adjusted,valid,_=stratified_correlation(x,np.repeat([0,1],4))
    assert raw[0,1]>.99 and abs(adjusted[0,1])<1e-12
    assert valid.tolist()==[True,True,False] and np.all(adjusted[2]==0)


def test_signed_edges_symmetry_no_loops_duplicates_and_knn_bounds():
    corr=np.array([[0,-.9,.5,0],[-.9,0,.2,0],[.5,.2,0,0],[0,0,0,0]])
    neighbors=top_neighbors(corr,np.array([True,True,True,False]),max_k=2,min_abs=.1)
    mi,mj=edge_indices(neighbors,1,'mutual');ui,uj=edge_indices(neighbors,1,'union')
    assert list(zip(mi,mj))==[(0,1)] and len(ui)==2
    a=adjacency(4,ui,uj,corr[ui,uj]);assert (a!=a.T).nnz==0 and np.all(a.diagonal()==0)
    assert a[0,1]==-.9 and a.getrow(3).nnz==0


def test_spearman_ties_negative_sign_and_seeded_strata_resampling():
    x=np.array([[0,2,0],[0,2,0],[1,1,0],[2,0,0]],dtype=float)
    c,valid,_=stratified_correlation(x,np.zeros(4),method='spearman')
    repeated,_,_=stratified_correlation(np.asfortranarray(x),np.zeros(4),method='spearman')
    np.testing.assert_array_equal(c,repeated)
    assert np.isclose(c[0,1],-1) and not valid[2]
    strata=np.repeat(np.arange(3),10)
    a=stratified_subsample(strata,.8,np.random.default_rng(42));b=stratified_subsample(strata,.8,np.random.default_rng(42))
    np.testing.assert_array_equal(a,b)
    assert len(np.unique(a))==24 and np.all(np.bincount(strata[a])==8)
