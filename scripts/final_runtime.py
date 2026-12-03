"""Five-minute engineering stability sampling; no scientific label access."""
from pathlib import Path
import time,json,statistics
import httpx,psutil
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'reports/final'

def main():
    start=json.loads((OUT/'startup.json').read_text(encoding='utf-8'))
    requests=[];samples=[]
    with httpx.Client(base_url='http://127.0.0.1:8000',timeout=30) as client:
        assert client.get('/health').json()['full_checkpoint_count']==5
        for mode in ['ensemble','single','baseline']:
            body={'target_gene':'ARID1A','model_id':'mean_response' if mode=='baseline' else 'full_signed','inference_mode':'ensemble' if mode=='ensemble' else 'single'}
            if mode=='single':body['seed']=17
            for _ in range(5):
                begin=time.perf_counter();r=client.post('/api/predict',json=body);elapsed=time.perf_counter()-begin
                assert r.status_code==200 and len(r.json()['response'])==2000
                requests.append({'mode':mode,'HTTP_seconds':elapsed,'model_seconds':r.json()['inference_seconds']})
        assert client.post('/api/predict',json={'target_gene':'NO_SUCH_GENE'}).status_code==404
        assert client.post('/api/predict',json={'target_gene':'ARID1A','inference_mode':'single'}).status_code==422
        begin=time.monotonic()
        for i in range(61):
            memory=json.loads((ROOT/'.runtime/backend-memory.json').read_text(encoding='utf-8'))
            samples.append({'seconds':time.monotonic()-begin,'RSS_MiB':memory['samples'][-1]['RSS_MiB']})
            r=client.post('/api/predict',json={'target_gene':'ARID1A'});assert r.status_code==200 and len(r.json()['response'])==2000
            if i%6==0:print(f'Stability sample {i}/60: {samples[-1]}',flush=True)
            if i<60:time.sleep(max(0,begin+(i+1)*5-time.monotonic()))
    result={'duration_seconds':time.monotonic()-begin,'requests':requests,'memory_samples':samples,'continuous_predictions':61,
            'steady_RSS_change_30s_to_end_MiB':samples[-1]['RSS_MiB']-samples[6]['RSS_MiB'],
            'memory_range_MiB':[min(s['RSS_MiB'] for s in samples),max(s['RSS_MiB'] for s in samples)],
            'scope':'Five-minute screening, not proof of absence of long-term leaks. No evaluation metrics or test labels.'}
    (OUT/'runtime-stability.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print('Runtime screening passed',flush=True)

if __name__=='__main__':main()
