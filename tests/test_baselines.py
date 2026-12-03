"""CPU baseline contracts, unseen-target inference and sealed labels."""
import numpy as np
import torch
from scipy import sparse
from sklearn.preprocessing import StandardScaler
from perturbgraph.models.baselines import ZeroEffect,MeanResponse,RidgeResponse
from perturbgraph.training.fit import fit_mlp
from perturbgraph.training.data import load_development_responses
from perturbgraph.training.features import control_gene_features
from perturbgraph.evaluation.metrics import evaluate


def toy():
    rng=np.random.default_rng(3)
    x=rng.normal(size=(14,5));weights=rng.normal(size=(5,2000))*.01
    return x[:10],x[10:],(x@weights)[:10].astype(np.float32),(x@weights)[10:].astype(np.float32)


def test_four_models_cpu_unseen_predictions_and_reproducibility():
    x,vx,y,vy=toy();scaler=StandardScaler().fit(x);x,vx=scaler.transform(x),scaler.transform(vx)
    models=[ZeroEffect().fit(x,y),MeanResponse().fit(x,y),RidgeResponse(10).fit(x,y)]
    model,history=fit_mlp(x,y,vx,vy,seed=7,max_epochs=30,patience=5)
    repeat,_=fit_mlp(x,y,vx,vy,seed=7,max_epochs=30,patience=5)
    assert all(p.device.type=='cpu' for p in model.parameters())
    np.testing.assert_array_equal(model.predict(vx),repeat.predict(vx))
    for fitted in models+[model]:
        pred=fitted.predict(vx)
        assert pred.shape==(4,2000) and np.isfinite(pred).all()
    assert models[0].parameter_count==0
    np.testing.assert_allclose(models[1].predict(vx),np.tile(y.mean(axis=0,dtype=np.float64),(4,1)),atol=1e-8)
    np.testing.assert_allclose(models[2].predict(vx),RidgeResponse(10).fit(x,y).predict(vx),atol=1e-12)
    assert history['best_epoch']<=history['epochs_run']


def test_constant_correlations_undefined_and_macro_is_per_target():
    truth=np.array([[1.,2.,3.],[3.,2.,1.]])
    frame,macro=evaluate(truth,np.zeros_like(truth),['a','b'])
    assert frame.Pearson.isna().all() and macro['Pearson'] is None
    assert macro['n_defined_Spearman']==0
    pred=np.array([[1.,2.,3.],[0.,0.,0.]])
    _,macro=evaluate(truth,pred,['a','b'])
    assert np.isclose(macro['RMSE'],np.sqrt(14/3)/2)


def test_test_response_canaries_never_enter_development(tmp_path):
    ids=np.array(['a','sealed','b']);splits=np.array(['train','test','validation']);genes=np.array(['g1','g2'])
    paths=[]
    for k,canary in enumerate([np.nan,1e30]):
        path=tmp_path/f'canary{k}.npz';paths.append(path)
        np.savez_compressed(path,target_ids=ids,splits=splits,gene_ids=genes,delta=np.array([[1.,2.],[canary,canary],[3.,4.]],dtype=np.float32))
    a,b=map(load_development_responses,paths)
    np.testing.assert_array_equal(a['y'],b['y'])
    assert a['decoded_target_ids']==['a','b'] and a['sealed_test_ids']==['sealed']
    assert np.isfinite(a['y']).all()


def test_control_features_are_finite_seeded_and_non_identity():
    rng=np.random.default_rng(4);x=sparse.csr_matrix(np.log1p(rng.poisson(1,size=(40,20))).astype(np.float32))
    a,_,names=control_gene_features(x,n_components=3,seed=12)
    b,_,_=control_gene_features(x,n_components=3,seed=12)
    assert a.shape==(20,6) and np.isfinite(a).all() and len(names)==6
    np.testing.assert_array_equal(a,b)
