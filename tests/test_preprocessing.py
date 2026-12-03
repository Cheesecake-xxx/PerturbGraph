"""Leakage, normalization denominators and aggregation invariants."""
import numpy as np
import pandas as pd
import pytest
from scipy import sparse
from perturbgraph.preprocessing import normalize_log_counts,target_split,hierarchical_mean


def test_panel_uses_full_library_not_panel_sum():
    raw=sparse.csc_matrix([[2,0],[1,3]],dtype=np.float32)
    result=normalize_log_counts(raw,[10,20],target_sum=10000)
    assert sparse.issparse(result)
    np.testing.assert_allclose(result.toarray(),np.log1p([[2000,0],[500,1500]]),rtol=1e-6)
    assert np.isfinite(result.data).all()
    with pytest.raises(ValueError):normalize_log_counts(raw,[0,20])


def test_gene_split_is_deterministic_and_disjoint():
    targets=[f'gene{i}' for i in range(104)]
    a=target_split(targets);b=target_split(targets[::-1]+targets)
    assert a==b and len(a)==104
    sets=[{k for k,v in a.items() if v==split} for split in ['train','validation','test']]
    assert not (sets[0]&sets[1] or sets[0]&sets[2] or sets[1]&sets[2])


def test_guides_are_equal_weighted_not_cells_or_group_count():
    metadata=pd.DataFrame({'guide_id':['a','a','b'],'n_cells':[1000,500,5]})
    response=np.array([[0,2],[2,4],[8,10]],dtype=float)
    # mean(a)=1, mean(b)=8, so target mean=4.5, regardless of cell counts.
    np.testing.assert_allclose(hierarchical_mean(response,metadata),[4.5,6.5])
