"""Verify actual development artifacts without reading sealed test responses."""
import hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd,joblib
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from perturbgraph.evaluation.metrics import evaluate
from perturbgraph.training.inference import predict_gene


def main():
    r=ROOT/'reports/stage3';a=ROOT/'artifacts/stage3';p=ROOT/'data/processed/norman2019-v1'
    access=json.loads((r/'data-access-audit.json').read_text());card=json.loads((a/'model-card.json').read_text())
    train,val,test=map(set,[access['train_ids'],access['validation_ids'],access['sealed_test_ids']])
    assert (len(train),len(val),len(test))==(73,16,15)
    assert not (train&val or train&test or val&test)
    assert set(access['numerically_decoded_response_ids'])==train|val
    assert set(access['scaler_fit_ids'])==train and access['test_response_rows_decoded']==0
    fixed=pd.read_csv(p/'target-splits.tsv',sep='\t').set_index('ensembl_id').split
    assert {x for x,v in fixed.items() if v=='train'}==train
    assert {x for x,v in fixed.items() if v=='validation'}==val
    scaler=joblib.load(a/'feature-scaler.joblib')
    with np.load(ROOT/'data/interim/stage3/development-data.npz',allow_pickle=False) as z:
        ids=z['target_ids'];splits=z['splits'];raw=z['raw_features'];y=z['responses']
        assert set(ids)==train|val and np.isfinite(raw).all() and np.isfinite(y).all()
        np.testing.assert_allclose(scaler.mean_,raw[splits=='train'].mean(axis=0),atol=1e-12)
        np.testing.assert_allclose(scaler.var_,raw[splits=='train'].var(axis=0),atol=1e-12)
        validation_truth={target:row for target,row in zip(ids[splits=='validation'],y[splits=='validation'])}
    comparison=pd.read_csv(r/'validation-comparison.tsv',sep='\t')
    roundtrip={}
    for name in card['selected']:
        with np.load(r/'validation'/(name.lower()+'.npz'),allow_pickle=False) as z:
            assert z['truth'].shape==z['prediction'].shape==(16,2000)
            assert set(z['target_ids'])==val
            assert z['gene_ids'].tolist()==card['gene_ids']
            np.testing.assert_array_equal(z['truth'],np.array([validation_truth[x] for x in z['target_ids']]))
            frame,macro=evaluate(z['truth'],z['prediction'],z['target_ids'])
            recorded=comparison.set_index('model').loc[name]
            for metric in ['MAE','RMSE','Pearson','Spearman']:
                if macro[metric] is None:assert pd.isna(recorded[metric])
                else:assert np.isclose(recorded[metric],macro[metric],atol=1e-12)
            # Saved-model inference on one target whose response never entered fitting.
            ids,pred=predict_gene(ROOT,name,str(z['target_ids'][0]))
            np.testing.assert_allclose(pred,z['prediction'][0],atol=2e-6)
            roundtrip[name]=True
    try:predict_gene(ROOT,'Ridge',next(iter(test)))
    except ValueError as error:assert 'sealed' in str(error)
    else:raise AssertionError('Test target inference was not rejected')
    assert all(x==0 for x in json.loads((r/'reproducibility.json').read_text()).values())
    for name,expected in access['input_sha256'].items():
        h=hashlib.sha256()
        with (p/name).open('rb') as handle:
            while block:=handle.read(4*1024*1024):h.update(block)
        assert h.hexdigest()==expected
    result={'status':'passed','fixed_split_unchanged':True,'stage2_bytes_unchanged':True,'test_labels_decoded':0,
        'test_predictions_generated':False,'scaler_train_targets_only':True,'finite_inputs_outputs':True,
        'output_dimension':2000,'per_target_metrics_recomputed':True,'saved_model_unseen_validation_roundtrip':roundtrip,
        'same_seed_exact_reproducibility':True}
    (r/'validation.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result,indent=2))


if __name__=='__main__':main()
