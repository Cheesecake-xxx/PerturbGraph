"""Render stage-2 scientific decisions and measured dataset statistics."""
import json,hashlib
from pathlib import Path
import h5py,numpy as np,pandas as pd
from anndata.io import read_elem
ROOT=Path(__file__).resolve().parents[1];R=ROOT/'reports/stage2';P=ROOT/'data/processed/norman2019-v1'


def table(df):
    def value(x):return str(x).replace('|','/').replace('\n',' ')
    return '\n'.join(['| '+' | '.join(df.columns)+' |','| '+' | '.join(['---']*len(df.columns))+' |']+['| '+' | '.join(value(x) for x in row)+' |' for row in df.itertuples(index=False,name=None)])


def main():
    summary=json.loads((R/'summary.json').read_text());validation=json.loads((R/'validation.json').read_text())
    assert validation['status']=='passed'
    with h5py.File(P/'cells-panel.h5ad','r') as f:obs,var,X=read_elem(f['obs']),read_elem(f['var']),read_elem(f['X'])
    comparison=[]
    for (label,gem),group in obs.loc[obs.role.eq('control')].groupby(['split','gemgroup'],observed=True):
        vectors={}
        for kind,sub in group.groupby('control_type',observed=True):
            ix=obs.index.get_indexer(sub.index);vectors[kind]=np.asarray(X[ix].mean(axis=0,dtype=np.float64)).ravel()
        difference=np.mean(list(vectors.values()),axis=0)-vectors['NegCtrl0_NegCtrl0']
        comparison.append({'split':label,'gemgroup':int(gem),'mean_abs_log_expression_difference':float(np.abs(difference).mean()),
                           'RMSE_log_expression_difference':float(np.sqrt(np.mean(difference**2))),
                           'max_abs_log_expression_difference':float(np.abs(difference).max())})
    pd.DataFrame(comparison).to_csv(R/'control-definition-comparison.tsv',sep='\t',index=False)
    counts=pd.read_csv(R/'control-split-gemgroup.tsv',sep='\t')
    counts=counts.groupby(['control_type','gemgroup'],as_index=False).n_cells.sum()
    mapping=pd.read_csv(R/'target-mapping.tsv',sep='\t');targets=pd.read_csv(P/'target-splits.tsv',sep='\t')
    panel=pd.read_csv(P/'gene-panel.tsv',sep='\t');missing=pd.read_csv(R/'unmatched-groups.tsv',sep='\t')
    source='https://github.com/thomasmaxwellnorman/Perturbseq_GI/blob/3b25109aeb9c0c2026bd70abd50304a0ad4e5395/GI_generate_populations.ipynb'
    header='本报告来自固定 Norman v1.4 本地文件及真实处理产物；本阶段未训练模型或构图。\n\n'
    reports={
    '01-control-selection.md':f'''# 对照选择与定义比较

原作者 notebook cell 8 以最常见四组为基础、明确排除 NegCtrl1_NegCtrl0；对照类型为 NegCtrl0/10/11 与 NegCtrl0 的组合。[固定源码]({source})。
因此主定义采用这三种非靶向标签，NegCtrl1 仍隔离；不是由模型测试表现选出来的。原作者排除 NegCtrl1 的具体原因未确证，不能将其描述成已证明的 off-target。
原始 7275 个扩展候选经预先固定的 QC 后保留 {int((obs.role=='control').sum())} 个；NegCtrl0 候选从 2038 变为 {int(((obs.role=='control')&obs.control_type.eq('NegCtrl0_NegCtrl0')).sum())} 个。

主要对照均值在每个 split×gemgroup 内先按三种 control_type 计算细胞平均，再对类型等权；NegCtrl0 单独均值保留为敏感性方案。此加权和 normalize_total 是本项目的透明建模协议，不宣称完整复现作者的归一化方法。
全部 104 个正式目标都有同 gemgroup 对照。对照按 control_type×gemgroup、固定种子42分配 train/validation/test 用途，各集合互斥；HVG仅使用train用途对照。每个集合内的目标共享该集合参考对照，响应误差仍有相关性，不能把目标/细胞数视为独立实验重复。

QC后每组数量：

{table(counts)}

详见 control-split-gemgroup.tsv（含用途）、control-definition-comparison.tsv（每用途/技术组的面板表达差异）。
两种定义造成最终目标响应平均绝对差异 {summary['control_definition_delta_mean_absolute_difference']:.6f}、最大绝对差异 {summary['control_definition_delta_max_absolute_difference']:.6f}，单位均为 log1p 归一化表达差值。
这些数值是定义敏感性，不是模型性能，不用于重新选择面板、划分或权重。
''',
    '02-gene-mapping.md':f'''# 基因标识与靶向映射

保留原始扰动标签、原始符号、标准符号与原始稳定Ensembl ID；没有按名字相似度合并。
原作者映射与官方 Ensembl 稳定 ID 查询交叉核验：

- C19orf26 → CBARP，ENSG00000099625。
- C3orf72 → FOXL2NB，ENSG00000206262。
- KIAA1804 → 原矩阵 RP5-862P8.2 → 当前 MAP3K21，ENSG00000143674。

官方原始响应保存在 ../evidence/stage2-ensembl-mapping.json；原作者依据保存在 ../evidence/norman-author-processing.json。
NCBI官方别名交叉来源：[CBARP](https://www.ncbi.nlm.nih.gov/gene/255057)、[FOXL2NB](https://www.ncbi.nlm.nih.gov/gene/401089)、[MAP3K21](https://www.ncbi.nlm.nih.gov/gene/84451)。
RHOXF2与RHOXF2B有不同的Ensembl ID，作者指出guide可能主要作用于后者。保留歧义，不自动改名，排除对应单基因扰动目标；两个表达基因节点不强行合并。
其余符号沿用数据版本中的注释，未声称已对全转录组执行当前HGNC更新。
完整105目标映射及排除理由见 target-mapping.tsv，正式目标 {len(targets)} 个。
''',
    '03-expression-preprocessing.md':f'''# 表达矩阵预处理与尺度

scPerturb处理源码直接读取 counts.mtx.gz，转置并按标签选择细胞；QC源码仅增加统计和唯一化标识，没有对X归一化。
结合原论文的UMI实验、整数值全量扫描、逐细胞计数核对和本地MD5，可以将该X作为原始UMI计数矩阵处理。
证据：../evidence/scperturb-source-excerpts.json、../evidence/stage2-count-scale-source.json、../data-audit/structure.json。

固定QC：good_coverage=True、number_of_cells=1、RNA ncounts≥1000、ngenes≥200、percent_mito≤20。没有按验证/测试响应调整阈值，也未施加最高RNA量阈值以免删除激活表型。20%是本项目可复现的初始质量协议，并非论文原样阈值，后续变化需另立版本和敏感性分析。
注意obs.UMI_count是guide UMI，不能用作RNA总量。

变换逐细胞为 log1p(10000×UMI/全部33694基因的RNA总量)。先以完整文库量归一化，之后截取面板，因此面板的归一化总量通常不等于10000，不能再次按面板归一化。
原始全基因矩阵保留在data/raw；正式 cells-panel.h5ad 的 X为log1p归一化表达，layers/counts为同一细胞和基因顺序的原始面板计数。
矩阵全程保持稀疏，仅条件级均值向量转为小型稠密数组。训练用途对照的完整全基因归一化矩阵另存data/interim/stage2/HVG-training-controls-fullgenes.h5ad。
正式维度 {summary['processed_shape']}；峰值工作集约 {summary['peak_process_working_set_mib']:.1f} MiB，实测流程耗时 {summary['elapsed_seconds']:.1f} 秒。
''',
    '04-gene-panel.md':f'''# 基因面板及筛选依据

最终 {len(panel)} 个基因，以稳定Ensembl ID作为固定节点顺序。gene-panel.tsv包含原始符号、标准符号、均值、离散度、训练对照检出数、强制保留/HVG选择原因。
先冻结104目标的划分，再使用 {summary['n_train_fit_controls']} 个train用途对照拟合Scanpy Seurat风格的均值分箱标准化离散度；候选需至少在1%（至少3个）训练对照中检出，排除MT-前缀的HVG候选。
全部104个合格目标按可靠ID强制保留，其余按训练对照标准化离散度排序补至2000。强制目标即使在对照中较少表达，也可因CRISPRa靶向任务保留，理由单独标注。
HVG候选共 {summary['n_HVG_candidates']} 个，故无需用大量低检出基因凑数。输入没有验证/测试扰动表达，也没有使用原始var中基于全部扰动的ncounts/ncells；这些全局基因统计已从模型接口移除。
其中 {int((~panel.hvg_score_defined).sum())} 个强制目标的对照离散度无法定义（低/无对照表达或零方差），用hvg_score_defined和hvg_score_status明确标记，保留原统计NaN而不伪造数值；它们不是由HVG分数选入，X与counts均无NaN。这些统计列不应不加处理地作为未来模型数值特征。
HVG-fit-control-ids.tsv记录全部拟合细胞，validation.json核实它们均为train用途对照。公开的实验目标列表用于强制保留节点，不读取其测试响应来选择特征。
''',
    '05-perturbation-responses.md':f'''# 条件平均扰动响应

每target×guide_id×gemgroup先计算log1p归一化表达的细胞平均，再减去同split×gemgroup的三类等权对照平均。
对每个guide先等权平均有效gemgroup的差值，再对guide_id等权平均得到目标响应；细胞多的guide不会自动获得更高权重。保留NegCtrl0单定义的相同层次计算。
每个扰动小组和每个对照类型至少5个细胞，否则标记为未匹配；本次 {summary['n_unmatched_groups']} 个扰动小组因细胞数不足未进入响应。

{table(missing)}

有效小组 {summary['n_response_groups']} 个、目标 {summary['n_response_targets']} 个。group元数据保存原始guide_id、gemgroup、细胞数和对照数量。
group-responses数组同时保存mean_log_expression、control_mean_log_expression、delta、delta_NegCtrl0。
target-responses.npz保存delta、delta_NegCtrl0、control_state、gene_ids、target_ids、splits；response-targets.tsv给出行顺序。完整原始标签位于cells-panel.obs及过程旁表。
guide_id是构建体标签，不保证是独立sgRNA或独立生物重复。此输出是均值log表达的差，不是log2 fold-change，也不是同一细胞配对反事实；没有随机一对一配对。
小组过少的细胞仍在QC后细胞矩阵中，是否参与条件响应以guide-gemgroup-metadata.tsv为准，不能将全部细胞直接视为等权条件训练样本。
''',
    '06-dataset-splits.md':f'''# 目标级训练/验证/测试划分

随机种子42，排序稳定Ensembl ID后用NumPy Generator置换；训练70%、验证15%、测试剩余。104个目标实际划分：{summary['target_split_counts']}。
同一基因全部guide和细胞均在一个集合；划分清单完整保存在target-splits.tsv，没有随机拆分单个扰动细胞。
对照并无扰动目标，另按control_type×gemgroup分配70/15/15用途；同一对照细胞不跨集合。拟合HVG仅用训练用途对照，验证/测试响应使用相应独立用途对照，避免共享同一批参考细胞。
组合干预不进入本版训练数据，RHOXF2歧义目标排除。未来引入组合时，包含留出目标的组合也不得进入训练。
cell-split-manifest.tsv.gz提供正式细胞级标签；data/interim/stage2/all-cell-decisions.tsv.gz保留所有原始细胞的QC与角色决定。validation.json已验证目标互斥和HVG拟合来源。
''',
    '07-data-quality.md':f'''# 自动化数据质量检查

真实产物验证状态：{validation['status']}。
检查范围：{', '.join(validation['checks'])}。
单元测试覆盖完整文库归一化分母、零文库拒绝、固定种子目标划分、guide等权聚合及既有标签/稀疏扫描测试。
QC-decisions-summary.tsv记录每类别QC失败的首个原因；全部多项指标与原始字段保存在过程旁表。现有单细胞标记不能保证已经排除所有未知双细胞或off-target。
原始MD5再次核验为c870e6967d91c017d9da827bab183cd6；未改动原始文件。没有将全细胞×全基因表达矩阵稠密化。
剩余科学限制：8个gemgroup主要是技术分组而非8个生物重复；多数目标缺少独立sgRNA重复；RHOXF2歧义未解决；固定QC可能影响某些激活表型；共享同用途对照仍令不同目标的响应误差相关。
这些限制没有被样本数放大或模型指标掩盖，本阶段没有模型指标。
'''}
    for name,text in reports.items():(R/name).write_text(header+text,encoding='utf-8')
    summary['status']='complete';summary['validation']='passed'
    (R/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    text='# 阶段2完成报告\n\n'+header+f"正式细胞矩阵：{summary['processed_shape']}；目标划分：{summary['target_split_counts']}。\n\n"+'\n'.join(f'- [{name[3:-3]}]({name})' for name in reports)+'\n\n正式数据位于data/processed/norman2019-v1；过程数据位于data/interim/stage2。验收通过后停止，等待检查，不开始模型开发。\n'
    (R/'08-stage2-completion.md').write_text(text,encoding='utf-8')
    (R/'README.md').write_text(text,encoding='utf-8')
    manifest=json.loads((P/'preprocessing-manifest.json').read_text());manifest['summary']=summary
    save=lambda path,obj:path.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
    save(P/'preprocessing-manifest.json',manifest)
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in P.iterdir() if p.is_file() and p.stat().st_size<10000000}
    save(R/'small-artifact-sha256.json',hashes)
    print('Rendered 8 reports; stage 2 complete')


if __name__=='__main__':main()
