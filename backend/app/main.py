"""Lifespan-loaded local inference. Start from backend with uvicorn app.main:app."""
from contextlib import asynccontextmanager
import logging,sys,time,uuid
from fastapi import FastAPI,Request,Query
from fastapi.middleware.cors import CORSMiddleware
from .core.config import ROOT,CORS_ORIGINS
sys.path.insert(0,str(ROOT/'src'))
from .schemas.contracts import (PredictionRequest,PredictionResponse,HealthResponse,SearchResponse,GeneDetail,
    NetworkResponse,NeighborResponse,ExplanationResponse,ModelResponse,PerformanceResponse)
from .services.studio import Studio,records,NOTE,SEEDS

log=logging.getLogger('perturbgraph.api')

def create_app(root=ROOT):
    @asynccontextmanager
    async def lifespan(app):
        app.state.studio=Studio(root)
        yield
        app.state.studio=None
    app=FastAPI(title='PerturbGraph CPU Inference',version='0.8.0',lifespan=lifespan)
    app.add_middleware(CORSMiddleware,allow_origins=CORS_ORIGINS,allow_methods=['GET','POST'],allow_headers=['Content-Type'])
    @app.middleware('http')
    async def logs(request,call_next):
        identifier=uuid.uuid4().hex;start=time.perf_counter()
        try:
            response=await call_next(request)
        except Exception:
            log.exception('request_failed id=%s method=%s path=%s',identifier,request.method,request.url.path)
            raise
        response.headers['X-Request-ID']=identifier
        log.info('request id=%s method=%s path=%s status=%s seconds=%.6f',identifier,request.method,request.url.path,response.status_code,time.perf_counter()-start)
        return response
    def service(request:Request):return request.app.state.studio
    @app.get('/health',response_model=HealthResponse)
    def health(request:Request):
        s=service(request)
        return dict(status='ok',device='cpu',models_loaded=len(s.models)==5,data_loaded=len(s.genes)==2000,full_checkpoint_count=len(s.models))
    @app.get('/api/genes',response_model=SearchResponse)
    def genes(request:Request,query:str=Query('',max_length=100),page:int=Query(1,ge=1),page_size:int=Query(25,ge=1,le=200)):
        return service(request).search(query,page,page_size)
    @app.get('/api/genes/{gene_id}',response_model=GeneDetail)
    def gene(gene_id:str,request:Request):
        s=service(request);return s.details[s.resolve(gene_id)]
    @app.get('/api/network',response_model=NetworkResponse)
    def network(request:Request,node_limit:int=Query(2000,ge=1,le=2000),edge_limit:int=Query(4596,ge=0,le=4596)):
        s=service(request);eligible=[e for e in s.edges if e['source_index']<node_limit and e['target_index']<node_limit]
        return dict(nodes=s.details[:node_limit],edges=eligible[:edge_limit],total_nodes=2000,total_edges=len(s.edges),truncated=node_limit<2000 or edge_limit<len(eligible))
    @app.get('/api/network/{gene_id}/neighbors',response_model=NeighborResponse)
    def neighbors(gene_id:str,request:Request):
        s=service(request);i=s.resolve(gene_id);pairs=sorted(s.neighbor[i],key=lambda p:(-abs(p[1]),p[0]))
        def entries(sign):return [dict(gene_id=s.genes[j]['gene_id'],symbol=s.genes[j]['symbol'],correlation=w,absolute_weight=abs(w),sign=1 if w>0 else -1) for j,w in pairs if (w>0)==sign]
        return dict(gene=s.genes[i],positive=entries(True),negative=entries(False))
    @app.post('/api/predict',response_model=PredictionResponse)
    def predict(request:Request,body:PredictionRequest):return service(request).predict(body)
    @app.get('/api/models',response_model=ModelResponse)
    def models(request:Request):
        s=service(request);items=[]
        for name in ['Zero-effect','Mean-response','Ridge','MLP','Full Signed GraphSAGE','No-Graph','Positive-only GraphSAGE']:
            lookup={'Full Signed GraphSAGE':'Full Signed GraphSAGE'}.get(name,name)
            stats=[r for r in s.performance if r['model']==lookup]
            live=name in ['Full Signed GraphSAGE','Mean-response']
            items.append(dict(model_id={'Full Signed GraphSAGE':'full_signed','Mean-response':'mean_response'}.get(name),name=name,
                architecture='19→32 SignedSAGE; target 19→16; shared decoder 48→32→1' if 'Graph' in name else name,
                parameters=int(s.versions.loc[s.versions.model.eq(name),'reported_parameter_count'].iloc[0]),
                seeds=SEEDS if 'Graph' in name else [42],training_targets=73,validation_targets=16,test_targets=15,
                context='K562, Norman2019 CRISPRa, fixed 2000 gene panel',status='frozen',realtime_inference=live,
                results=stats,ensemble_performance_measured=False))
        return dict(items=items,deployment_note=NOTE)
    @app.get('/api/explanations/{gene_id}',response_model=ExplanationResponse)
    def explanations(gene_id:str,request:Request):
        s=service(request);i=s.resolve(gene_id);gene=s.genes[i];local=s.local.loc[s.local.target_id.eq(gene['gene_id'])];branches=s.branches.loc[s.branches.target_id.eq(gene['gene_id'])]
        available=not branches.empty or not local.empty
        return dict(gene=gene,status='available' if available else 'unavailable',method='saved stage7 reference replacement and inference-only branch zeroing',
            feature_effects=s.feature_effects if available else [],branch_effects=records(branches),local_effects=records(local),
            limitations=['Feature effects are global validation summaries, not target-specific unless local_effects is present.','Model sensitivity is not biological causality. No new explanation computed.'])
    @app.get('/api/reports/performance',response_model=PerformanceResponse)
    def performance(request:Request):return dict(records=service(request).performance,source='reports/stage7/performance-summary.tsv',note=NOTE)
    return app

app=create_app()
