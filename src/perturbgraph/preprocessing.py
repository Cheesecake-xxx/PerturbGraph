"""CPU sparse preprocessing and hierarchical condition means, without model fitting."""
import numpy as np
from scipy import sparse


def normalize_log_counts(counts, full_library_sizes, target_sum=10000):
    """Denominators refer to all measured genes, even when counts is a panel."""
    sizes=np.asarray(full_library_sizes,dtype=np.float64)
    if np.any(~np.isfinite(sizes)) or np.any(sizes<=0):
        raise ValueError('Library sizes must be positive and finite')
    matrix=sparse.diags(target_sum/sizes) @ counts.astype(np.float64)
    matrix=matrix.tocsc()
    np.log1p(matrix.data,out=matrix.data)
    return matrix.astype(np.float32)


def target_split(targets,seed=42):
    """Split only unique gene identifiers; input order cannot alter the split."""
    names=np.array(sorted(set(targets)))
    if len(names)<20:
        raise ValueError('Too few targets for the configured three-way split')
    order=np.random.default_rng(seed).permutation(names)
    n_train=round(.70*len(names));n_val=round(.15*len(names))
    return {str(x):label for label,items in [('train',order[:n_train]),('validation',order[n_train:n_train+n_val]),('test',order[n_train+n_val:])] for x in items}


def hierarchical_mean(vectors,metadata):
    """Average gemgroups within guide, then guides equally; no cell-count weighting."""
    guide_means=[]
    for guide in sorted(set(metadata['guide_id'])):
        where=np.flatnonzero(metadata['guide_id'].to_numpy()==guide)
        guide_means.append(np.mean(vectors[where],axis=0,dtype=np.float64))
    if not guide_means:
        raise ValueError('No matched guide groups')
    return np.mean(guide_means,axis=0,dtype=np.float64)


def read_csc_columns(handle,columns,rows):
    """Read only requested compressed columns and select rows while still sparse."""
    group=handle['X'];ptr=group['indptr'][:];blocks=[]
    n=int(group.attrs['shape'][0])
    # Consecutive runs limit reads; no full expression matrix enters memory.
    columns=np.asarray(columns,dtype=int)
    for run in np.split(columns,np.flatnonzero(np.diff(columns)!=1)+1):
        if len(run)==0:continue
        lo,hi=int(ptr[run[0]]),int(ptr[run[-1]+1])
        block=sparse.csc_matrix((group['data'][lo:hi],group['indices'][lo:hi],ptr[run[0]:run[-1]+2]-lo),shape=(n,len(run)))
        blocks.append(block[rows,:])
    return sparse.hstack(blocks,format='csc')
