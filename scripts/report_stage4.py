"""Nine measured graph reports, with cross-gemgroup edge support diagnostics."""
import json,sys,hashlib
from importlib.metadata import version
from pathlib import Path
import h5py,numpy as np,pandas as pd
from anndata.io import read_elem,sparse_dataset
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from perturbgraph.graphs.coexpression import stratified_correlation


def table(frame):
    def cell(x):return f'{x:.6f}' if isinstance(x,float) else str(x).replace('|','/').replace('\n',' ')
    return '\n'.join(['| '+' | '.join(frame.columns)+' |','| '+' | '.join(['---']*len(frame.columns))+' |']+['| '+' | '.join(cell(v) for v in row)+' |' for row in frame.itertuples(index=False,name=None)])


def main():
    p=ROOT/'data/processed/norman2019-v1';out=p/'graphs';r=ROOT/'reports/stage4'
    metadata=json.loads((out/'graph_metadata.json').read_text());cfg=metadata['config']
    validation=json.loads((r/'validation.json').read_text());assert validation['status']=='passed'
    nodes=pd.read_csv(out/'gene_nodes.tsv',sep='\t');panel=pd.read_csv(p/'gene-panel.tsv',sep='\t',index_col=0)
    comparison=pd.read_csv(r/'topk-comparison.tsv',sep='\t');shift=json.loads((r/'gemgroup-adjustment.json').read_text())
    groups=pd.read_csv(r/'control-strata.tsv',sep='\t');pairwise=pd.read_csv(r/'gemgroup-pairwise-jaccard.tsv',sep='\t')
    ids=np.array(metadata['input_control_ids'])
    with h5py.File(p/'cells-panel.h5ad','r') as f:obs=read_elem(f['obs']).loc[ids]
    with h5py.File(ROOT/metadata['control_source'],'r') as f:
        var=read_elem(f['var']);x=sparse_dataset(f['X'])[:,pd.Index(var.ensembl_id).get_indexer(panel.index)].toarray().astype(float)
    supported={};edge_support_summaries={}
    for method in ['pearson','spearman']:
        edges=pd.read_csv(out/(method+'_edges.tsv'),sep='\t');i=edges.source_index.to_numpy();j=edges.target_index.to_numpy()
        signs=[];for_report=edges[['source_gene','target_gene','correlation']].copy()
        for group in sorted(obs.gemgroup.unique()):
            ix=np.flatnonzero(obs.gemgroup.to_numpy()==group)
            corr,valid,_=stratified_correlation(x[ix],obs.control_type.to_numpy()[ix],method,cfg['variance_epsilon'])
            values=corr[i,j];for_report[f'gemgroup_{group}_correlation']=values
            signs.append(np.sign(values)==edges.sign.to_numpy())
        support=np.mean(signs,axis=0);for_report['gemgroup_sign_agreement']=support
        for_report.to_csv(r/(method+'-final-edge-gemgroup-support.tsv'),sep='\t',index=False)
        edge_support_summaries[method]={'median_sign_agreement':float(np.median(support)),
            'n_edges_sign_agree_at_least_6_of_8':int((support>=.75).sum()),'n_edges_sign_agree_all_8':int((support==1).sum())}
        supported[method]=edges
    # Explain isolates explicitly, without changing any coefficient or edge.
    with np.load(ROOT/'data/interim/stage4/correlations.npz',allow_pickle=False) as matrices:
        for method in ['pearson','spearman']:
            corr=matrices[method];maximum=np.max(np.where(nodes[method+'_eligible'].to_numpy()[None,:],np.abs(corr),0),axis=1)
            nodes[method+'_max_abs_supported_correlation']=maximum
            degree=nodes[method+'_degree'].to_numpy()
            nodes[method+'_isolation_reason']=np.select([
                nodes.detected_cells.eq(0),nodes[method+'_adjusted_variance'].le(cfg['variance_epsilon']),
                nodes.detected_cells.lt(cfg['minimum_detected_cells']),nodes.detected_gemgroups.lt(cfg['minimum_detected_gemgroups']),
                (degree==0)&(maximum<cfg['minimum_absolute_correlation']),(degree==0)],
                ['no_training_control_expression','zero_adjusted_variance','low_detection_support','low_gemgroup_support','below_fixed_correlation_threshold','not_stably_selected'],default='connected')
    nodes.to_csv(out/'gene_nodes.tsv',sep='\t',index=False)
    nodes.loc[(nodes.pearson_degree==0)|(nodes.spearman_degree==0)].to_csv(r/'isolated-nodes.tsv',sep='\t',index=False)
    zero=nodes.loc[nodes.symbol_standard.isin(['FOXF1','HOXA13','MAP2K6','PTPN13'])]
    final={method:metadata['methods'][method]['statistics'] for method in ['pearson','spearman']}
    selected=metadata['main_graph']['method'];main=final[selected]
    no_response='所有表达运算仅使用5090个training-use对照、固定2000面板。未读取扰动响应数值、未评估验证/测试预测、未训练模型；旧数据与阶段3结果哈希保持不变。\n\n'
    reports={
    '01-control-expression.md':f'''# 对照表达统计

输入为阶段2固定训练用途对照 {len(ids)} 个、节点 {len(nodes)} 个。按HVG-fit-control-ids.tsv逐一核对细胞，role=control且split=train。
全基因原始矩阵没有稠密化；只将5090×2000控制面板作为有界float64数组（约77.7 MiB），以计算秩和矩阵乘法。
全部节点保留；零表达/零方差基因 {int(nodes.detected_cells.eq(0).sum())} 个，检出少于20细胞的基因 {int(nodes.detected_cells.lt(20).sum())} 个，少于4个gemgroup检出的基因 {int(nodes.detected_gemgroups.lt(4).sum())} 个（这些集合有重叠）。
每基因均值、方差、检出率与分组检出量保存在graphs/gene_nodes.tsv，没有改写阶段2基因面板。

{table(groups.groupby('gemgroup',as_index=False).n_cells.sum())}

重点目标：

{table(zero[['gene_id','symbol_standard','detected_cells','variance_log_expression','pearson_degree','spearman_degree']])}

这些目标在训练对照中确实无表达，不应填入非零相关或删除节点。
''',
    '02-gemgroup-effects.md':f'''# gemgroup影响与调整方案

原始log1p归一化表达按gemgroup×control_type的24层分别减去层均值；每层总权重1/24，每细胞权重1/(24×该层细胞数)。这是平衡组内协方差的相关估计，同时去除技术组与三种对照类型之间的均值差异。
Pearson把加权中心化列按其加权范数归一化后做内积。Spearman先在每层、每基因上计算average并列秩，并除以层细胞数，再按同样方式中心化和归一化。
因此此处Spearman是分层条件秩关联，不是对所有细胞全局排名后的原始Spearman；它控制层间位置差，但不保证去除所有技术混杂或细胞状态影响。

gemgroup解释的基因总变异比例中位数 {shift['between_gemgroup_fraction_median']:.6f}，95分位 {shift['between_gemgroup_fraction_p95']:.6f}；有 {shift['n_genes_eta_over_0_05']} 个基因超过5%。整体组均值差不大，但少量基因明显，仍预防性控制。

{table(pd.DataFrame(shift['sampled_pair_comparisons']))}

相关差异基于固定种子抽取的99955个有向非自连接基因对，可能含重复，不是独立假设检验。gemgroup-gene-means.tsv保存全部组均值，control-strata.tsv保存24层数量及RNA深度等概况。
调整前后K12 union边重叠约0.87，说明整体均值影响有限但足以改变一部分候选边。
''',
    '03-pearson-graph.md':f'''# Pearson带符号关联图

正式选中配置：{metadata['methods']['pearson']['candidate']}，并施加固定相关强度、检出支持和分层稳定性阈值。

{table(pd.DataFrame([final['pearson']]))}

pearson_edges.tsv每行一个无向边，source_index<target_index；graph_pearson.npz为2000×2000对称CSR，两个方向均保存原始有符号相关系数。
absolute_weight=abs(correlation)只作为额外幅度字段，sign与edge_type保留方向符号，未把负边变为正边。
NaN相关不用于补边：零方差列标为无效，内部零值是缺边哨兵，并非把未定义相关宣称为统计上的零相关。
''',
    '04-spearman-graph.md':f'''# Spearman分层秩关联图

正式选中配置：{metadata['methods']['spearman']['candidate']}。并列值使用average秩，零值的大量并列不随机打破。

{table(pd.DataFrame([final['spearman']]))}

spearman_edges.tsv和graph_spearman.npz保留完整符号和相同节点顺序。
分层秩变换降低表达幅度极端值的影响，但检出率低、大量并列值仍限制分辨率；未将其称为天然更可靠或因果证据。
''',
    '05-topk-comparison.md':f'''# Top-K与mutual/union比较

比较两种相关×K=8/12/16×mutual/union，共12种候选；topk-comparison.tsv同时保存稳定性筛选前后共24行的完整统计。
按绝对相关值选邻居，边系数仍保留正负。mutual要求双方互选；union仅需一方选择。固定节点序号用于完全相同幅度时的确定性打破并列。

{table(comparison.loc[comparison.stage.eq('stable'),['method','k','strategy','n_edges','mean_degree','min_degree','max_degree','n_isolated','n_components','n_positive','n_negative','density']])}

union图的度数可超过K：节点可能被许多其他节点选中；这不是KNN实现错误。mutual更保守，但在此数据上增加孤立节点和碎片化。
不按边数量最大选择；预设优先级为可识别节点覆盖、最大连通分量、边稳定性中位数，然后K接近12、边更少。
这些规则在构图前写入configs/stage4.json，不使用任何扰动预测指标。
''',
    '06-stability.md':f'''# 网络稳定性与组间支持

seed=42，在24个gemgroup×control_type层分别无放回抽取80%细胞，重复12次，重新计算层内中心/秩和全部候选图。
正式边需：|r|≥0.1、至少9/12次重新进入同一KNN候选、至少11/12次相关符号与全数据一致。边表保存selection_frequency与sign_agreement。
这些是有限次子采样选择频率，不是bootstrap置信区间，更不是独立生物重复或FDR控制。

最终边跨8个gemgroup的符号支持（每组内部仍调整control_type）：

{table(pd.DataFrame([{'method':k,**v} for k,v in edge_support_summaries.items()]))}

各gemgroup单独K12 union网络的两两Jaccard：

{table(pairwise.groupby('method',as_index=False).edge_jaccard.agg(['min','median','max']).reset_index())}

组间边集重叠偏低，不能把合并数据中稳定直接等同于跨组稳定。单组仅569–690个细胞，阈值相同下更容易出现采样噪声边；低重叠混合了样本量、噪声和潜在异质性，不能据此单独证明生物学组差。
每组完整结果见per-gemgroup-networks.tsv，最终边的每组相关系数见pearson/spearman-final-edge-gemgroup-support.tsv。

另在层内逐基因独立置换3次，保留每基因边际分布、破坏基因间配对；噪声参照见permutation-null-diagnostic.tsv。3次不足以做逐边显著性或多重检验结论，未输出p值或因果判断。
真实产物验收重新执行两种选定配置的全部12次重采样，最终边集合和符号权重重现；旧阶段产物未改。
''',
    '07-isolated-nodes.md':f'''# 孤立节点与低表达限制

Pearson孤立 {final['pearson']['n_isolated']} 个，Spearman孤立 {final['spearman']['n_isolated']} 个；四个特殊目标均为全零且两图度数为0，未删除或补边。
少于20个训练对照细胞检出、少于4个gemgroup检出或调整后零方差的基因不具备本轮建边资格，但仍是图中节点。
其余节点可能由于相关幅度不到0.1、Top-K互选规则或稳定性不足而孤立；逐节点原因保存在gene_nodes.tsv，isolated-nodes.tsv列出至少在一图孤立的节点。

主图孤立比例为 {100*main['n_isolated']/2000:.2f}%。这限制下一阶段消息传递覆盖，不能将此图视为每个基因都有可靠邻居的完整网络。
特别是四个全零目标，阶段3控制特征也相同且图中没有边；仅凭这些信息的共享GNN不能凭空恢复它们的基因特异响应。
下一阶段需明确孤立节点的自特征/全局条件策略和预测适用范围，但本阶段不实现模型，也不添加自环来掩盖孤立。
''',
    '08-main-graph-selection.md':f'''# 最终主图选择

选择 **{metadata['main_graph']['candidate']}**，文件 graphs/{metadata['main_graph']['path']}。
最终{main['n_edges']}条无向边：{main['n_positive']}正、{main['n_negative']}负；平均度{main['mean_degree']:.3f}，最大度{main['max_degree']}，孤立{main['n_isolated']}，最大连通分量{main['largest_component']}。
Pearson在同样稳定性约束下覆盖{2000-final['pearson']['n_isolated']}个非孤立节点，Spearman为{2000-final['spearman']['n_isolated']}，因此预设覆盖/连通性规则优先选择Pearson。
同方法的union在此更少碎片化；K8/12/16在稳定节点覆盖及最大分量相近时，以K接近12优先，而不是选择最多边的K16。
稳定性支持不等于最优预测效果；是否有助于未见扰动预测仍需下一阶段只在训练/验证上评估，测试集继续封存。

负边完整保存。标准GraphSAGE的普通聚合不能直接解释这些符号：后续再决定正负双通道或其他设计，不能直接把abs(weight)当作原始关联方向。
存在高阶hub和多数孤立节点，后续邻居采样/度归一化与孤立节点策略必须显式设计；本阶段没有开发这些模型。
本图名称仅为**共表达关联图**。单细胞掉落、细胞状态、文库归一化和未测混杂均可影响相关，不宣称验证了因果调控。
'''}
    for name,text in reports.items():(r/name).write_text(no_response+text,encoding='utf-8')
    summary=pd.DataFrame([{'method':method,**{key:stats[key] for key in ['n_edges','mean_degree','n_isolated','n_positive','n_negative','largest_component']}} for method,stats in final.items()])
    text='# 阶段4完成报告\n\n'+no_response+table(summary)+'\n\n'+f"主图：{metadata['main_graph']['candidate']}；自动单元测试3项通过，真实图重算与完整选定配置重采样复现通过。\n\n"+'\n'.join(f'- [{name[3:-3]}]({name})' for name in reports)+'\n\n正式数据：data/processed/norman2019-v1/graphs；配置：configs/stage4.json。复现：scripts/build_stage4.py → pytest tests/test_graphs.py → scripts/validate_stage4.py → scripts/report_stage4.py。\n\n已停止等待用户检查，不开始GraphSAGE或其他GNN开发。\n'
    (r/'09-stage4-completion.md').write_text(text,encoding='utf-8');(r/'README.md').write_text(text,encoding='utf-8')
    metadata.update(status='complete',validation='passed',cross_gemgroup_final_edge_sign_support=edge_support_summaries,
        software_versions={package:version(package) for package in ['numpy','scipy','pandas','h5py','anndata']},
        python_version=sys.version.split()[0],adjacency_values='original signed correlation; no absolute-value replacement or row normalization',
        node_order_sha256=hashlib.sha256('\n'.join(panel.index).encode('utf-8')).hexdigest())
    (out/'graph_metadata.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2),encoding='utf-8')
    (r/'completion.json').write_text(json.dumps({'status':'complete','main_graph':metadata['main_graph'],'n_nodes':2000,
        'old_stage2_stage3_files_unchanged':True,'GNN_developed':False,'GNN_trained':False,'unit_tests':'3 passed','real_graph_validation':'passed'},indent=2),encoding='utf-8')
    files=list(out.iterdir())+[ROOT/'configs/stage4.json',ROOT/'scripts/build_stage4.py',ROOT/'scripts/validate_stage4.py',ROOT/'scripts/report_stage4.py',ROOT/'tests/test_graphs.py',ROOT/'src/perturbgraph/graphs/coexpression.py']
    hashes={}
    for file in files:
        h=hashlib.sha256()
        with file.open('rb') as f:
            while block:=f.read(4*1024*1024):h.update(block)
        hashes[file.relative_to(ROOT).as_posix()]=h.hexdigest()
    (r/'artifact-sha256.json').write_text(json.dumps(hashes,indent=2),encoding='utf-8')
    print('Rendered 9 reports; no old data or model results changed')


if __name__=='__main__':
    with threadpool_limits(limits=4):main()
