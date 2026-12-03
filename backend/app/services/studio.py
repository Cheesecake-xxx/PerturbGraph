"""Startup-only read-only artifact loading and serialized CPU inference."""
import json, logging, threading, time, difflib
from pathlib import Path
import joblib
import numpy as np
import pandas as pd
import torch
from fastapi import HTTPException

from perturbgraph.training.gnn_inputs import load_graphsage_inputs
from perturbgraph.models.gnn.checkpoint import load_checkpoint
from perturbgraph.evaluation.holdout import file_sha256
from ..core.config import CPU_THREADS

log=logging.getLogger('perturbgraph.api')
SEEDS=[17,29,43,71,101]
NOTE='Deployment averages five prediction vectors. Published five-seed mean metrics are NOT measured ensemble performance.'
SCALE='condition-mean log1p(10000 * UMI / full-library total) difference; not log2 fold change'

def records(frame):
    return json.loads(frame.to_json(orient='records'))  # JSON null for undefined statistics

class Studio:
    def __init__(self, root):
        self.root=Path(root);self.lock=threading.Lock()
        torch.set_num_threads(CPU_THREADS)
        if torch.version.cuda is not None:raise RuntimeError('CPU-only PyTorch build required')
        freeze=json.loads((self.root/'reports/stage6B/freeze.json').read_text(encoding='utf-8'))
        expected=freeze['frozen_file_sha256']
        stage7=json.loads((self.root/'reports/stage7/artifact-sha256.json').read_text(encoding='utf-8'))
        self.checked={}
        def verify(relative,provenance_digest=None):
            if relative in self.checked:
                if provenance_digest is not None and self.checked[relative]!=provenance_digest:raise RuntimeError('Conflicting checkpoint provenance')
                return
            digest=expected.get(relative,stage7.get(relative,provenance_digest))
            if digest is None or file_sha256(self.root/relative)!=digest:raise RuntimeError('Artifact integrity failure: '+relative)
            self.checked[relative]=digest
        for relative in ['data/processed/norman2019-v1/gene-panel.tsv','data/processed/norman2019-v1/target-splits.tsv',
            'src/perturbgraph/models/gnn/perturbation_conditioned_graphsage.py','src/perturbgraph/models/gnn/checkpoint.py',
            'src/perturbgraph/models/layers/signed_sage_conv.py','src/perturbgraph/training/gnn_inputs.py',
            'data/processed/norman2019-v1/graphs/gene_nodes.tsv','data/processed/norman2019-v1/graphs/pearson_edges.tsv',
            'data/processed/norman2019-v1/graphs/graph_pearson.npz','data/processed/norman2019-v1/graphs/graph_metadata.json',
            'artifacts/stage3/all-panel-gene-control-features.npz','artifacts/stage3/feature-scaler.joblib',
            'reports/stage3/features.json','reports/stage3/data-access-audit.json']:
            verify(relative)
        self.inputs=load_graphsage_inputs(self.root)
        nodes=pd.read_csv(self.root/'data/processed/norman2019-v1/graphs/gene_nodes.tsv',sep='\t')
        self.edges=records(pd.read_csv(self.root/'data/processed/norman2019-v1/graphs/pearson_edges.tsv',sep='\t'))
        self.neighbor=[[] for _ in range(2000)]
        for e in self.edges:
            self.neighbor[e['source_index']].append((e['target_index'],e['correlation']))
            self.neighbor[e['target_index']].append((e['source_index'],e['correlation']))
        self.genes=[];self.details=[];self.aliases={}
        for i,row in nodes.iterrows():
            ns=self.neighbor[i]
            gene=dict(gene_id=row.gene_id,symbol=row.symbol_standard,symbol_raw=row.symbol_raw,node_index=i,in_panel=True,
                degree=len(ns),positive_neighbors=sum(w>0 for _,w in ns),negative_neighbors=sum(w<0 for _,w in ns),isolated=not ns)
            self.genes.append(gene)
            detail={**gene,'features':dict(zip(self.inputs.feature_names,self.inputs.raw_features[i].tolist())),
                'standardized_features':dict(zip(self.inputs.feature_names,self.inputs.node_features[i].tolist())),
                'expression_statistics':{k:float(row[k]) for k in ['mean_log_expression','variance_log_expression','detected_cells','detection_rate','detected_gemgroups']}}
            self.details.append(detail)
            for alias in [row.gene_id,row.symbol_standard,row.symbol_raw]:self.aliases.setdefault(str(alias).casefold(),set()).add(i)
        self.models={};self.metadata={}
        for seed in SEEDS:
            relative=f'artifacts/stage6/full_signed-seed{seed}.pt';verify(relative)
            model,metadata=load_checkpoint(self.root/relative,expected_gene_ids=self.inputs.gene_ids)
            if metadata['provenance']['seed']!=seed or metadata['provenance']['graph_mode']!='full_signed' or not metadata['trained']:raise RuntimeError('Checkpoint provenance mismatch')
            if metadata['provenance']['feature_names']!=list(self.inputs.feature_names):raise RuntimeError('Feature order mismatch')
            for path,digest in metadata['provenance']['input_sha256'].items():
                if not path.startswith('data/interim/'):verify(path,digest)
            self.models[seed]=model.eval();self.metadata[seed]=metadata
        verify('artifacts/stage3/mean-response.joblib')
        self.mean=joblib.load(self.root/'artifacts/stage3/mean-response.joblib')
        for name in ['performance-summary.tsv','local-explanations.tsv','branch-effects.tsv','feature-effect-summary.tsv']:
            relative='reports/stage7/'+name;verify(relative)
        self.performance=records(pd.read_csv(self.root/'reports/stage7/performance-summary.tsv',sep='\t'))
        verify('reports/stage6B/frozen-model-versions.tsv')
        self.versions=pd.read_csv(self.root/'reports/stage6B/frozen-model-versions.tsv',sep='\t')
        self.local=pd.read_csv(self.root/'reports/stage7/local-explanations.tsv',sep='\t')
        self.branches=pd.read_csv(self.root/'reports/stage7/branch-effects.tsv',sep='\t')
        self.feature_effects=records(pd.read_csv(self.root/'reports/stage7/feature-effect-summary.tsv',sep='\t'))
        self.zero_ids={self.inputs.gene_ids[i] for i in range(2000) if np.all(self.inputs.raw_features[i]==0)}

    def resolve(self,value):
        matches=self.aliases.get(value.strip().casefold(),set())
        if not matches:raise HTTPException(404,'Gene is not in the fixed 2000-gene panel')
        if len(matches)>1:raise HTTPException(409,'Ambiguous gene symbol; use Ensembl ID')
        return next(iter(matches))

    def search(self,query,page,page_size):
        q=query.strip().casefold()
        found=[i for i,g in enumerate(self.genes) if not q or any(q in str(g[k]).casefold() for k in ['gene_id','symbol','symbol_raw'])]
        if q and not found:
            aliases=difflib.get_close_matches(q,self.aliases.keys(),n=30,cutoff=.6)
            found=sorted({i for alias in aliases for i in self.aliases[alias]})
        return dict(items=[self.genes[i] for i in found[(page-1)*page_size:page*page_size]],total=len(found),page=page,page_size=page_size)

    def ranked(self,vector,indices):
        return [dict(gene_id=self.genes[int(i)]['gene_id'],symbol=self.genes[int(i)]['symbol'],delta=float(vector[int(i)])) for i in indices]

    def predict(self,request):
        index=self.resolve(request.target_gene);gene=self.genes[index];start=time.perf_counter()
        with self.lock,torch.inference_mode():
            seeds=SEEDS if request.inference_mode=='ensemble' else [request.seed]
            if request.model_id=='full_signed':
                values=[self.models[s](self.inputs.node_features,self.inputs.graph,self.inputs.node_features[index:index+1]).numpy()[0].copy() for s in seeds]
                vector=np.stack(values).mean(axis=0)
            else:
                seeds=[];vector=self.mean.predict(np.zeros((1,19)))[0]
        if vector.shape!=(2000,) or not np.isfinite(vector).all():raise RuntimeError('Invalid model output')
        warnings=['Research model: Signed GraphSAGE did not outperform Mean-response. Coexpression edges are not causal regulation.']
        if gene['gene_id'] in self.zero_ids:warnings.append('ZERO_FEATURE_TARGET: current input features cannot distinguish FOXF1, HOXA13, MAP2K6 and PTPN13; target-specific biological effects are unsupported.')
        if gene['isolated']:warnings.append('ISOLATED_TARGET: no graph neighbors; global conditioning supplies target information.')
        elapsed=time.perf_counter()-start
        log.info('prediction model=%s mode=%s seeds=%s target=%s seconds=%.6f',request.model_id,request.inference_mode,seeds,gene['gene_id'],elapsed)
        return dict(target=gene,model_id=request.model_id,model_name='Full Signed GraphSAGE' if request.model_id=='full_signed' else 'Mean-response',
            inference_mode=request.inference_mode,seeds=seeds,gene_ids=list(self.inputs.gene_ids),response=vector.tolist(),
            top_absolute=self.ranked(vector,np.argsort(-abs(vector),kind='stable')[:20]),
            top_positive=self.ranked(vector,np.flatnonzero(vector>0)[np.argsort(-vector[vector>0],kind='stable')[:20]]),
            top_negative=self.ranked(vector,np.flatnonzero(vector<0)[np.argsort(vector[vector<0],kind='stable')[:20]]),
            warnings=warnings,expression_scale=SCALE,inference_seconds=elapsed,deployment_strategy_note=NOTE)
