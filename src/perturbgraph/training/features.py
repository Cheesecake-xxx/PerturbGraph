import numpy as np
from sklearn.decomposition import TruncatedSVD


def control_gene_features(matrix,n_components=16,seed=42):
    """Gene descriptors from training-role control expression alone, without edges."""
    mean=np.asarray(matrix.mean(axis=0,dtype=np.float64)).ravel()
    second=np.asarray(matrix.power(2).mean(axis=0,dtype=np.float64)).ravel()
    variance=np.maximum(second-mean**2,0)
    detection=np.asarray((matrix>0).mean(axis=0,dtype=np.float64)).ravel()
    svd=TruncatedSVD(n_components=n_components,random_state=seed)
    scores=svd.fit_transform(matrix).astype(np.float64)
    centered=scores-scores.mean(axis=0)
    cov=np.asarray(matrix.T@centered)/matrix.shape[0]
    denominator=np.sqrt(variance[:,None])*centered.std(axis=0)[None,:]
    correlations=np.divide(cov,denominator,out=np.zeros_like(cov),where=denominator>1e-12)
    correlations=np.clip(correlations,-1,1)
    features=np.column_stack([mean,variance,detection,correlations]).astype(np.float64)
    if not np.isfinite(features).all():raise ValueError('Nonfinite control-derived features')
    return features,svd,['control_mean_log_expression','control_variance_log_expression','control_detection_rate']+[f'control_component_correlation_{i+1:02d}' for i in range(n_components)]
