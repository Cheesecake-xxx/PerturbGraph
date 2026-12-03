"""Actual frozen artifacts, no test responses or new scientific evaluation."""
from pathlib import Path
import sys, time, json
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pytest
import torch
from fastapi.testclient import TestClient

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'backend'))
from app.main import create_app

@pytest.fixture(scope='module')
def client():
    denied={'target-responses.npz','guide-gemgroup-responses.npz','cells-panel.h5ad','NormanWeissman2019_filtered.h5ad','test-truth.npz'}
    def guard(event,args):
        if event=='open' and isinstance(args[0],str) and Path(args[0]).name in denied:
            raise AssertionError('API attempted to open a forbidden response/expression file')
    sys.addaudithook(guard)
    with TestClient(create_app()) as c:yield c

def test_health_and_startup_models(client):
    r=client.get('/health');assert r.status_code==200
    assert r.json()['full_checkpoint_count']==5 and r.json()['device']=='cpu'
    assert all(not m.training for m in client.app.state.studio.models.values())

def test_search_detail_and_features(client):
    r=client.get('/api/genes',params={'query':'FOXF1'}).json()
    assert r['total']>=1 and all(g['in_panel'] for g in r['items'])
    g=client.get('/api/genes/FOXF1').json()
    assert len(g['features'])==19 and g['isolated'] and g['degree']==0
    assert all(v==0 for v in g['features'].values())
    assert client.get('/api/genes',params={'query':g['gene_id']}).json()['items'][0]['gene_id']==g['gene_id']
    assert len(client.get('/api/genes',params={'page':2,'page_size':10}).json()['items'])==10

def test_network_exact_order_and_signs(client):
    r=client.get('/api/network');assert r.status_code==200
    network=r.json();s=client.app.state.studio
    assert [g['gene_id'] for g in network['nodes']]==list(s.inputs.gene_ids)
    assert len(network['edges'])==4596
    assert sum(e['sign']<0 for e in network['edges'])==679
    assert all(e['source_index']<e['target_index'] and e['sign']*e['correlation']>0 for e in network['edges'])
    subset=client.get('/api/network',params={'node_limit':20}).json()
    assert subset['truncated'] and all(e['target_index']<20 for e in subset['edges'])

def test_neighbors(client):
    s=client.app.state.studio;i=next(i for i,n in enumerate(s.neighbor) if any(w<0 for _,w in n))
    r=client.get('/api/network/'+s.genes[i]['gene_id']+'/neighbors').json()
    assert all(e['correlation']<0 for e in r['negative'])
    assert all(e['correlation']>0 for e in r['positive'])
    assert len(r['positive'])+len(r['negative'])==s.genes[i]['degree']

def test_ensemble_offline_mean_and_top20(client):
    s=client.app.state.studio;i=s.resolve('ARID1A')
    r=client.post('/api/predict',json={'target_gene':'ARID1A'});assert r.status_code==200
    result=r.json();pred=np.array(result['response'])
    with torch.inference_mode():
        individual=np.stack([m(s.inputs.node_features,s.inputs.graph,s.inputs.node_features[i:i+1]).numpy()[0] for m in s.models.values()])
    np.testing.assert_array_equal(pred,individual.mean(axis=0))
    assert len(pred)==len(result['gene_ids'])==2000
    assert [x['gene_id'] for x in result['top_absolute']]==[result['gene_ids'][j] for j in np.argsort(-abs(pred),kind='stable')[:20]]
    for key,indices in [('top_positive',np.flatnonzero(pred>0)[np.argsort(-pred[pred>0],kind='stable')[:20]]),('top_negative',np.flatnonzero(pred<0)[np.argsort(pred[pred<0],kind='stable')[:20]])]:
        assert [x['gene_id'] for x in result[key]]==[result['gene_ids'][j] for j in indices]
        assert [x['delta'] for x in result[key]]==pred[indices].tolist()

@pytest.mark.parametrize('seed',[17,29,43,71,101])
def test_single_seed_matches_loaded_checkpoint(client,seed):
    s=client.app.state.studio;i=s.resolve('ARID1A')
    result=client.post('/api/predict',json={'target_gene':'ARID1A','inference_mode':'single','seed':seed}).json()
    with torch.inference_mode():expected=s.models[seed](s.inputs.node_features,s.inputs.graph,s.inputs.node_features[i:i+1]).numpy()[0]
    np.testing.assert_array_equal(result['response'],expected)

def test_zero_warning_and_baseline(client):
    r=client.post('/api/predict',json={'target_gene':'FOXF1'}).json()
    assert any('ZERO_FEATURE_TARGET' in w for w in r['warnings'])
    other=client.post('/api/predict',json={'target_gene':'HOXA13'}).json()
    assert r['response']==other['response']
    baseline=client.post('/api/predict',json={'target_gene':'ARID1A','model_id':'mean_response','inference_mode':'single'})
    assert baseline.status_code==200 and len(baseline.json()['response'])==2000

@pytest.mark.parametrize('body,status',[({'target_gene':'NOT_A_PANEL_GENE'},404),({'target_gene':'ARID1A','model_id':'invalid'},422),({'target_gene':'ARID1A','inference_mode':'single'},422),({'target_gene':'ARID1A','seed':17},422),({'target_gene':''},422)])
def test_bad_requests(client,body,status):assert client.post('/api/predict',json=body).status_code==status

def test_static_reports_explanations_and_cors(client):
    assert client.get('/api/models').status_code==200
    assert len(client.get('/api/reports/performance').json()['records'])==14
    assert client.get('/api/explanations/PTPN13').json()['status']=='available'
    assert client.get('/api/explanations/ARID1A').json()['status']=='unavailable'
    assert client.get('/api/genes/NONEXISTENT').status_code==404
    assert client.get('/api/genes',params={'page':0}).status_code==422
    assert client.options('/api/predict',headers={'Origin':'http://localhost:5173','Access-Control-Request-Method':'POST'}).headers['access-control-allow-origin']=='http://localhost:5173'
    assert '/api/predict' in client.get('/openapi.json').json()['paths']

def test_concurrent_requests_and_no_reload(client,monkeypatch):
    original=list(client.app.state.studio.models.values())
    def forbidden(*a,**k):raise AssertionError('request reloaded model')
    monkeypatch.setattr(torch,'load',forbidden)
    with ThreadPoolExecutor(max_workers=4) as pool:
        responses=list(pool.map(lambda _:client.post('/api/predict',json={'target_gene':'ARID1A'}),range(4)))
    assert all(r.status_code==200 for r in responses)
    assert all(r.json()['response']==responses[0].json()['response'] for r in responses)
    assert original==list(client.app.state.studio.models.values())
