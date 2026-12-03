from typing import Literal
from pydantic import BaseModel, ConfigDict, Field, model_validator

class PredictionRequest(BaseModel):
    model_config = ConfigDict(extra='forbid')
    target_gene: str = Field(min_length=1, max_length=100)
    model_id: Literal['full_signed','mean_response'] = 'full_signed'
    inference_mode: Literal['ensemble','single'] = 'ensemble'
    seed: Literal[17,29,43,71,101] | None = None

    @model_validator(mode='after')
    def valid_mode(self):
        if self.model_id == 'full_signed' and self.inference_mode == 'single' and self.seed is None:
            raise ValueError('Single-seed GraphSAGE requires seed')
        if self.inference_mode == 'ensemble' and self.seed is not None:
            raise ValueError('Ensemble uses all five seeds; omit seed')
        if self.model_id == 'mean_response' and (self.inference_mode != 'single' or self.seed is not None):
            raise ValueError('Mean-response requires single mode without seed')
        return self

class Gene(BaseModel):
    gene_id: str
    symbol: str
    symbol_raw: str
    node_index: int
    in_panel: bool = True
    degree: int
    positive_neighbors: int
    negative_neighbors: int
    isolated: bool

class GeneDetail(Gene):
    features: dict[str,float]
    standardized_features: dict[str,float]
    expression_statistics: dict[str,float]

class SearchResponse(BaseModel):
    items: list[Gene]
    total: int
    page: int
    page_size: int
    catalog_scope: str = 'fixed_2000_gene_panel'

class Edge(BaseModel):
    source_gene: str
    target_gene: str
    source_index: int
    target_index: int
    correlation: float
    absolute_weight: float
    sign: int
    edge_type: str

class NetworkResponse(BaseModel):
    nodes: list[GeneDetail]
    edges: list[Edge]
    total_nodes: int
    total_edges: int
    truncated: bool
    graph_kind: str = 'signed undirected coexpression association; not causal regulation'

class RankedResponse(BaseModel):
    gene_id: str
    symbol: str
    delta: float

class PredictionResponse(BaseModel):
    target: Gene
    model_id: str
    model_name: str
    inference_mode: str
    seeds: list[int]
    gene_ids: list[str]
    response: list[float]
    top_absolute: list[RankedResponse]
    top_positive: list[RankedResponse]
    top_negative: list[RankedResponse]
    warnings: list[str]
    expression_scale: str
    inference_seconds: float
    deployment_strategy_note: str

class HealthResponse(BaseModel):
    status: str
    device: str
    models_loaded: bool
    data_loaded: bool
    full_checkpoint_count: int

class NeighborResponse(BaseModel):
    gene: Gene
    positive: list[dict[str,str|float|int]]
    negative: list[dict[str,str|float|int]]
    weight_semantics: str = 'signed coexpression correlation; not causal direction'

class ExplanationResponse(BaseModel):
    gene: Gene
    status: Literal['available','unavailable']
    method: str
    feature_effects: list[dict]
    branch_effects: list[dict]
    local_effects: list[dict]
    limitations: list[str]

class ModelResponse(BaseModel):
    items: list[dict]
    deployment_note: str

class PerformanceResponse(BaseModel):
    records: list[dict]
    source: str
    note: str
