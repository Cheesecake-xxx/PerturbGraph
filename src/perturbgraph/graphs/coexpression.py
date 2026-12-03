"""Deterministic stratified correlation and signed undirected top-K graphs."""
import numpy as np
from scipy import sparse
from scipy.stats import rankdata
from scipy.sparse.csgraph import connected_components


def stratified_correlation(expression,strata,method='pearson',epsilon=1e-12):
    """Equal-weight within-stratum covariance, normalized to a correlation.

    Spearman uses average ranks within each stratum, divided by stratum size.
    This is a conditional rank association, not pooled global Spearman.
    Constant columns return zero sentinels plus an explicit validity mask.
    """
    # Canonical memory layout keeps reduction order identical for CSR/CSC readers.
    x=np.asarray(expression,dtype=np.float64,order='C');strata=np.asarray(strata)
    if x.ndim!=2 or len(strata)!=len(x) or not np.isfinite(x).all():raise ValueError('Invalid correlation input')
    if method not in ['pearson','spearman']:raise ValueError('Unsupported correlation')
    groups=np.unique(strata);z=np.empty_like(x)
    for group in groups:
        where=np.flatnonzero(strata==group);values=x[where]
        if method=='spearman':values=rankdata(values,axis=0,method='average')/len(where)
        z[where]=(values-values.mean(axis=0))/np.sqrt(len(groups)*len(where))
    variances=np.einsum('ij,ij->j',z,z)
    valid=variances>epsilon
    norms=np.sqrt(variances)
    np.divide(z,norms[None,:],out=z,where=norms[None,:]>np.sqrt(epsilon))
    z[:,~valid]=0
    corr=np.clip(z.T@z,-1,1);corr=(corr+corr.T)*.5;np.fill_diagonal(corr,0)
    return corr,valid,variances


def top_neighbors(corr,eligible,max_k=16,min_abs=.1):
    """Stable ties use fixed node index; rank by magnitude but preserve sign."""
    score=np.abs(corr).copy();score[:,~eligible]=-np.inf;score[~eligible,:]=-np.inf
    np.fill_diagonal(score,-np.inf)
    order=np.argsort(-score,axis=1,kind='stable')[:,:max_k]
    weights=np.take_along_axis(score,order,axis=1)
    order[weights<min_abs]=-1
    return order


def edge_indices(neighbors,k,strategy):
    n=len(neighbors);directed=np.zeros((n,n),dtype=bool)
    a=np.repeat(np.arange(n),min(k,neighbors.shape[1]));b=neighbors[:,:k].ravel();valid=b>=0
    directed[a[valid],b[valid]]=True
    if strategy=='mutual':undirected=directed&directed.T
    elif strategy=='union':undirected=directed|directed.T
    else:raise ValueError('Unknown KNN strategy')
    return np.where(np.triu(undirected,1))


def adjacency(n,i,j,weights):
    return sparse.csr_matrix((np.r_[weights,weights],(np.r_[i,j],np.r_[j,i])),shape=(n,n))


def graph_statistics(n,i,j,weights,eligible):
    matrix=adjacency(n,i,j,weights);degree=np.diff(matrix.indptr)
    count,labels=connected_components(matrix,directed=False)
    sizes=np.bincount(labels,minlength=count)
    return {'n_nodes':n,'n_edges':len(i),'mean_degree':float(degree.mean()),'min_degree':int(degree.min()),
        'max_degree':int(degree.max()),'n_isolated':int((degree==0).sum()),
        'n_isolated_eligible':int(((degree==0)&eligible).sum()),'n_components':int(count),
        'largest_component':int(sizes.max()),'n_positive':int((weights>0).sum()),'n_negative':int((weights<0).sum()),
        'density':float(2*len(i)/(n*(n-1))),
        'correlation_min':float(weights.min()) if len(weights) else None,'correlation_max':float(weights.max()) if len(weights) else None,
        'abs_weight_median':float(np.median(np.abs(weights))) if len(weights) else None,
        'abs_weight_p05':float(np.quantile(np.abs(weights),.05)) if len(weights) else None,
        'abs_weight_p95':float(np.quantile(np.abs(weights),.95)) if len(weights) else None}


def stratified_subsample(strata,fraction,rng):
    return np.sort(np.concatenate([rng.choice(np.flatnonzero(strata==s),size=max(2,int(len(np.flatnonzero(strata==s))*fraction)),replace=False) for s in np.unique(strata)]))


def graph_selection_score(record):
    return (-record['n_isolated_eligible'],record['largest_component'],record['median_selection_frequency'],
            -abs(record['k']-12),-record['n_edges'],record['method']=='pearson')
