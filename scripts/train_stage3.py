"""CPU baselines on fixed development targets only; test responses remain sealed."""
import hashlib,json,sys,time,platform
from pathlib import Path
import numpy as np,pandas as pd,h5py,joblib,torch
from anndata.io import read_elem,sparse_dataset
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from perturbgraph.models.baselines import ZeroEffect,MeanResponse,RidgeResponse
from perturbgraph.training.features import control_gene_features
from perturbgraph.training.data import load_development_responses
from perturbgraph.training.fit import ResourceMonitor,fit_mlp,seed_cpu
from perturbgraph.evaluation.metrics import evaluate


def save(path,obj):path.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        while block:=f.read(4*1024*1024):h.update(block)
    return h.hexdigest()


def main():
    cfg=json.loads((ROOT/'configs/stage3.json').read_text());seed_cpu(cfg['seed'])
    p=ROOT/'data/processed/norman2019-v1';r=ROOT/'reports/stage3';a=ROOT/'artifacts/stage3';inter=ROOT/'data/interim/stage3'
    for folder in [r,a,inter,r/'validation']:folder.mkdir(parents=True,exist_ok=True)
    # Verify all immutable stage-2 files without interpreting sealed response values.
    expected=json.loads((ROOT/'reports/stage2/artifact-sha256.json').read_text())
    input_hashes={}
    for file in p.iterdir():
        if file.is_file():
            digest=sha(file);assert digest==expected[file.relative_to(ROOT).as_posix()]
            input_hashes[file.name]=digest
    data=load_development_responses(p/'target-responses.npz')
    split_manifest=pd.read_csv(p/'target-splits.tsv',sep='\t')
    assert split_manifest.groupby('split').size().to_dict()=={'test':15,'train':73,'validation':16}
    by_id=split_manifest.set_index('ensembl_id').split
    assert all(by_id.loc[t]==s for t,s in zip(data['target_ids'],data['splits']))
    assert not set(data['decoded_target_ids'])&set(data['sealed_test_ids'])
    panel=pd.read_csv(p/'gene-panel.tsv',sep='\t',index_col=0)
    assert np.array_equal(panel.index.to_numpy(),data['gene_ids']) and len(panel)==2000
    fit_ids=pd.read_csv(ROOT/'reports/stage2/HVG-fit-control-ids.tsv',sep='\t').iloc[:,0].astype(str).to_numpy()
    with ResourceMonitor() as feature_resource:
        with h5py.File(ROOT/'data/interim/stage2/HVG-training-controls-fullgenes.h5ad','r') as f:
            control_var=read_elem(f['var']);control_obs=read_elem(f['obs'])
            assert np.array_equal(control_obs.index.astype(str),fit_ids)
            locations=pd.Index(control_var.ensembl_id).get_indexer(panel.index)
            assert np.all(locations>=0)
            matrix=sparse_dataset(f['X'])[:,locations].tocsr()
        # Independently check that every fitting cell is a training control.
        with h5py.File(p/'cells-panel.h5ad','r') as f:meta=read_elem(f['obs'])
        assert meta.loc[fit_ids].role.eq('control').all() and meta.loc[fit_ids].split.eq('train').all()
        features,svd,names=control_gene_features(matrix,cfg['control_components'],cfg['seed'])
    joblib.dump(svd,a/'control-svd.joblib')
    np.savez_compressed(a/'all-panel-gene-control-features.npz',features=features,gene_ids=data['gene_ids'],feature_names=np.array(names))
    positions=panel.index.get_indexer(data['target_ids']);assert np.all(positions>=0)
    raw_features=features[positions]
    train=data['splits']=='train';val=data['splits']=='validation'
    scaler=StandardScaler().fit(raw_features[train])
    transformed=scaler.transform(raw_features);assert np.isfinite(transformed).all()
    joblib.dump(scaler,a/'feature-scaler.joblib')
    np.savez_compressed(inter/'development-data.npz',raw_features=raw_features,features=transformed,
        responses=data['y'],target_ids=data['target_ids'],splits=data['splits'],gene_ids=data['gene_ids'],feature_names=np.array(names))
    save(r/'data-access-audit.json',{'train_ids':data['target_ids'][train].tolist(),'validation_ids':data['target_ids'][val].tolist(),
        'sealed_test_ids':data['sealed_test_ids'],'numerically_decoded_response_ids':data['decoded_target_ids'],
        'test_response_rows_decoded':0,'test_predictions_generated':False,'scaler_fit_ids':data['target_ids'][train].tolist(),
        'control_feature_fit_cell_count':len(fit_ids),'control_source':'stage2 training-role controls only','input_sha256':input_hashes})
    save(r/'features.json',{'names':names,'feature_dim':len(names),'control_fit_shape':list(matrix.shape),
        'svd_explained_variance_ratio':svd.explained_variance_ratio_.tolist(),'feature_resource':feature_resource.result,
        'scaler_fit_targets':int(train.sum()),'constant_features':np.flatnonzero(scaler.var_==0).tolist(),
        'all_zero_feature_development_targets':data['target_ids'][np.all(raw_features==0,axis=1)].tolist()})
    del matrix,meta
    x,y=transformed[train],data['y'][train];vx,vy=transformed[val],data['y'][val];vids=data['target_ids'][val]
    trials=[];chosen={};resources=[];metrics=[];repro={}
    def record_trial(name,hyper,model,monitor,extra=None):
        before=time.perf_counter();prediction=model.predict(vx);predict_seconds=time.perf_counter()-before
        frame,macro=evaluate(vy,prediction,vids)
        record={'model':name,'hyperparameters':hyper,'validation':macro,'parameter_count':int(model.parameter_count),
                'training_resource':monitor.result,'validation_batch_prediction_seconds':predict_seconds,**(extra or {})}
        trials.append(record)
        if name not in chosen or macro['RMSE']<chosen[name]['record']['validation']['RMSE']:
            chosen[name]={'model':model,'prediction':prediction.copy(),'frame':frame,'record':record}
        print(name,hyper,'validation_macro_RMSE',macro['RMSE'],flush=True)
    for name,model in [('Zero-effect',ZeroEffect()),('Mean-response',MeanResponse())]:
        with ResourceMonitor() as monitor:model.fit(x,y)
        record_trial(name,{},model,monitor)
    for alpha in cfg['ridge_alphas']:
        with ResourceMonitor() as monitor:model=RidgeResponse(alpha).fit(x,y)
        record_trial('Ridge',{'alpha':alpha},model,monitor)
    for hidden in cfg['MLP_hidden_sizes']:
        with ResourceMonitor() as monitor:
            model,history=fit_mlp(x,y,vx,vy,hidden=hidden,weight_decay=cfg['MLP_weight_decay'],seed=cfg['seed'],
                max_epochs=cfg['MLP_max_epochs'],patience=cfg['MLP_patience'],dropout=cfg['MLP_dropout'],lr=cfg['MLP_learning_rate'])
        pd.DataFrame(history['history']).to_csv(r/f'MLP-hidden-{hidden}-history.tsv',sep='\t',index=False)
        record_trial('MLP',{'hidden':hidden,'weight_decay':cfg['MLP_weight_decay'],'dropout':cfg['MLP_dropout']},model,monitor,
                     {'best_epoch':history['best_epoch'],'epochs_run':history['epochs_run']})
    # Repeat selected fits on exactly the same development inputs, without selecting again.
    best=chosen['Ridge'];repeat=RidgeResponse(best['record']['hyperparameters']['alpha']).fit(x,y).predict(vx)
    repro['Ridge_max_prediction_difference']=float(np.abs(repeat-best['prediction']).max())
    best=chosen['MLP'];again,repeat_history=fit_mlp(x,y,vx,vy,hidden=best['record']['hyperparameters']['hidden'],
        weight_decay=cfg['MLP_weight_decay'],seed=cfg['seed'],max_epochs=cfg['MLP_max_epochs'],patience=cfg['MLP_patience'],
        dropout=cfg['MLP_dropout'],lr=cfg['MLP_learning_rate'])
    repro['MLP_max_prediction_difference']=float(np.abs(again.predict(vx)-best['prediction']).max())
    assert repro['Ridge_max_prediction_difference']<1e-7 and repro['MLP_max_prediction_difference']<1e-7
    for name,item in chosen.items():
        slug=name.lower();frame=item['frame'];frame.insert(0,'model',name);metrics.append(frame)
        np.savez_compressed(r/'validation'/f'{slug}.npz',truth=vy,prediction=item['prediction'],target_ids=vids,gene_ids=data['gene_ids'])
        row={'model':name,**item['record']['validation']};resources.append({'model':name,'parameter_count':item['model'].parameter_count,
            **item['record']['training_resource'],'prediction_seconds_16_targets':item['record']['validation_batch_prediction_seconds']})
        if name=='MLP':torch.save({'state_dict':item['model'].state_dict(),'input_dim':x.shape[1],'output_dim':y.shape[1],
            'hyperparameters':item['record']['hyperparameters'],'gene_ids':data['gene_ids'].tolist()},a/'mlp.pt')
        else:joblib.dump(item['model'],a/f'{slug}.joblib')
    comparison=pd.DataFrame([{'model':name,**item['record']['validation']} for name,item in chosen.items()])
    comparison.to_csv(r/'validation-comparison.tsv',sep='\t',index=False)
    pd.concat(metrics,ignore_index=True).to_csv(r/'validation-per-target.tsv',sep='\t',index=False)
    pd.DataFrame(resources).to_csv(r/'selected-model-resources.tsv',sep='\t',index=False)
    save(r/'training-trials.json',trials);save(r/'reproducibility.json',repro)
    save(a/'model-card.json',{'config':cfg,'gene_ids':data['gene_ids'].tolist(),'feature_names':names,
        'selected':{name:item['record'] for name,item in chosen.items()},'training_ids':data['target_ids'][train].tolist(),
        'validation_ids':vids.tolist(),'test_evaluated':False,'expression_scale':'mean log1p normalized CRISPRa response difference'})
    # All stage2 files must remain byte-identical after training.
    assert all(sha(p/name)==digest for name,digest in input_hashes.items())
    save(r/'completion.json',{'status':'trained_pending_final_validation','models':list(chosen),'n_train':73,'n_validation':16,
        'n_test_sealed':15,'input_features':x.shape[1],'output_genes':y.shape[1],'test_evaluated':False,
        'stage2_inputs_unchanged':True,'device':'cpu','seed':cfg['seed'],'python':platform.python_version(),
        'torch':torch.__version__,'numpy':np.__version__,'best_validation_model':comparison.sort_values('RMSE').iloc[0]['model']})
    print(comparison.to_string(index=False),flush=True)


if __name__=='__main__':
    with threadpool_limits(limits=4):main()
