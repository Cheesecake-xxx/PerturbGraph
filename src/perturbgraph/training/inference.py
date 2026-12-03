"""Load locally produced CPU artifacts and predict a panel gene from control features."""
import json
from pathlib import Path
import joblib,numpy as np,torch
from perturbgraph.models.baselines.mlp import MLPResponse


def predict_gene(root,model_name,target_id):
    root=Path(root);directory=root/'artifacts/stage3'
    card=json.loads((directory/'model-card.json').read_text())
    access=json.loads((root/'reports/stage3/data-access-audit.json').read_text())
    if target_id in access['sealed_test_ids']:raise ValueError('Stage-3 test targets are sealed; no test inference performed')
    with np.load(directory/'all-panel-gene-control-features.npz',allow_pickle=False) as data:
        genes=data['gene_ids'];indices=np.flatnonzero(genes==target_id)
        if len(indices)!=1:raise ValueError('Target must uniquely map to the fixed stage-2 panel')
        features=data['features'][indices]
        assert genes.tolist()==card['gene_ids']
    x=joblib.load(directory/'feature-scaler.joblib').transform(features)
    if not np.isfinite(x).all():raise ValueError('Nonfinite inference features')
    if model_name=='MLP':
        payload=torch.load(directory/'mlp.pt',map_location='cpu',weights_only=True)
        hp=payload['hyperparameters'];model=MLPResponse(payload['input_dim'],payload['output_dim'],hp['hidden'],hp['dropout'])
        model.load_state_dict(payload['state_dict'])
    else:
        names={'Zero-effect':'zero-effect','Mean-response':'mean-response','Ridge':'ridge'}
        if model_name not in names:raise ValueError('Unknown baseline')
        model=joblib.load(directory/(names[model_name]+'.joblib'))
    prediction=model.predict(x)[0]
    assert prediction.shape==(2000,) and np.isfinite(prediction).all()
    return genes,prediction
