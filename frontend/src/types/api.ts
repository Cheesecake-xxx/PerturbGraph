export interface Gene {gene_id:string;symbol:string;symbol_raw:string;node_index:number;in_panel:boolean;degree:number;positive_neighbors:number;negative_neighbors:number;isolated:boolean}
export interface Detail extends Gene {features:Record<string,number>;standardized_features:Record<string,number>;expression_statistics:Record<string,number>}
export interface Edge {source_gene:string;target_gene:string;source_index:number;target_index:number;correlation:number;absolute_weight:number;sign:number;edge_type:string}
export interface Network {nodes:Detail[];edges:Edge[];total_nodes:number;total_edges:number;truncated:boolean;graph_kind:string}
export interface Health {status:string;device:string;models_loaded:boolean;data_loaded:boolean;full_checkpoint_count:number}
export interface Ranked {gene_id:string;symbol:string;delta:number}
export interface Prediction {target:Gene;model_id:string;model_name:string;inference_mode:string;seeds:number[];gene_ids:string[];response:number[];top_absolute:Ranked[];top_positive:Ranked[];top_negative:Ranked[];warnings:string[];expression_scale:string;inference_seconds:number;deployment_strategy_note:string}
export interface Model {model_id:string|null;name:string;architecture:string;parameters:number;seeds:number[];training_targets:number;validation_targets:number;test_targets:number;context:string;status:string;realtime_inference:boolean;ensemble_performance_measured:boolean}
export interface Performance {split:string;model:string;MAE_mean:number|null;MAE_std:number|null;RMSE_mean:number|null;Pearson_mean:number|null;Spearman_mean:number|null}
export interface Explanation {gene:Gene;status:'available'|'unavailable';method:string;feature_effects:Record<string,string|number>[];branch_effects:Record<string,string|number>[];local_effects:Record<string,string|number>[];limitations:string[]}
export interface Neighbor {gene_id:string;symbol:string;correlation:number;absolute_weight:number;sign:number}
export interface Neighbors {gene:Gene;positive:Neighbor[];negative:Neighbor[];weight_semantics:string}
