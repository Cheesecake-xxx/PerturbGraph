import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr


def evaluate(truth,prediction,target_ids):
    """Per-target metrics; constant-vector correlations remain undefined."""
    truth,prediction=np.asarray(truth),np.asarray(prediction)
    if truth.shape!=prediction.shape or truth.ndim!=2 or len(truth)!=len(target_ids):raise ValueError('Metric dimensions disagree')
    if not np.isfinite(truth).all() or not np.isfinite(prediction).all():raise ValueError('Nonfinite input to metrics')
    rows=[]
    for target,y,p in zip(target_ids,truth,prediction):
        constant=np.ptp(y)==0 or np.ptp(p)==0
        rows.append({'target_id':target,'MAE':float(np.abs(y-p).mean()),'RMSE':float(np.sqrt(np.mean((y-p)**2))),
                     'Pearson':np.nan if constant else float(pearsonr(y,p).statistic),
                     'Spearman':np.nan if constant else float(spearmanr(y,p).statistic),
                     'correlation_status':'undefined_constant_vector' if constant else 'defined'})
    frame=pd.DataFrame(rows);macro={k:float(frame[k].mean()) if frame[k].notna().any() else None for k in ['MAE','RMSE','Pearson','Spearman']}
    macro.update(n_targets=len(frame),n_defined_Pearson=int(frame.Pearson.notna().sum()),n_defined_Spearman=int(frame.Spearman.notna().sum()))
    return frame,macro
