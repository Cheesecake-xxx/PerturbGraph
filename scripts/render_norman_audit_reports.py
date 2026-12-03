"""Render six reviewable reports from measured audit artifacts, without recomputing features."""
import json
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'reports/data-audit'


def read(name):
    return json.loads((OUT/name).read_text(encoding='utf-8'))


def table(headers,rows):
    def cell(x):
        return str(x).replace('|','\\|').replace('\n',' ')
    return '\n'.join(['| '+' | '.join(map(cell,headers))+' |',
                      '| '+' | '.join(['---']*len(headers))+' |']+
                     ['| '+' | '.join(map(cell,row))+' |' for row in rows])


def write(name,text):
    (OUT/name).write_text(text.strip()+'\n',encoding='utf-8')


def main():
    s,l,c,e=map(read,['structure.json','label-summary.json','control-audit.json','execution.json'])
    metadata=read('metadata-profiles.json')
    download=json.loads((ROOT/'reports/download-audit/download-verification.json').read_text(encoding='utf-8'))
    final=read('final-integrity.json')
    targets=pd.read_csv(OUT/'single-target-summary.tsv',sep='\t')
    control_table=pd.read_csv(OUT/'control-guide-summary.tsv',sep='\t')
    author='https://github.com/thomasmaxwellnorman/Perturbseq_GI/blob/3b25109aeb9c0c2026bd70abd50304a0ad4e5395/GI_generate_populations.ipynb'
    library='https://github.com/thomasmaxwellnorman/Perturbseq_GI/blob/3b25109aeb9c0c2026bd70abd50304a0ad4e5395/perturbseq/cell_population.py#L180'
    scperturb='https://github.com/sanderlab/scPerturb/blob/b69f72a070a92bcbaf41e7f9897b11598109ab48/dataset_processing/notebooks/data_processing_JS.ipynb'
    provenance='所有细胞、基因、表达和标签统计均来自本次本地 h5ad 实读或由其生成的审计表，不使用旧元数据规模替代。原始文件始终只读；没有进行正式筛选、划分、归一化、构图或训练。'
    write('01-download-report.md',f'''# 数据下载与校验报告

{provenance}

| 项目 | 结果 |
|---|---|
| 固定版本 | scPerturb v1.4，Zenodo 13350497 |
| 文件 | `NormanWeissman2019_filtered.h5ad` |
| 实际字节数 | {download['size_bytes']} |
| 实际 MD5 | `{download['md5']}` |
| 本地 SHA256 | `{download['sha256']}` |
| 校验完成 UTC | {download['verified_at_utc']} |
| 审计后 MD5 | `{final['md5_after_audit']}` |
| 下载/审计前后字节一致 | {final['raw_bytes_unchanged']} |

数据位置：`data/raw/NormanWeissman2019_filtered.h5ad`。
来源：[固定记录](https://zenodo.org/records/13350497)，[实际下载入口]({download['source']})。
许可：CC BY 4.0；原始研究 Norman et al., Science 2019，[DOI](https://doi.org/10.1126/science.aax4438)。

使用 4 MiB 缓冲区流式写 `.h5ad.part`，完成后重新分块读取磁盘文件计算 MD5/SHA256；字节数和 MD5 全部通过后才改名。
本次未复用旧正式文件。没有下载其他单细胞数据集。失败会保留 JSONL 错误事件与临时文件，不会发布为正式数据。

证据：[下载事件](../download-audit/events.jsonl)、[重新读取的官方元数据](../download-audit/official-metadata.json)、[下载校验 JSON](../download-audit/download-verification.json)、[审计后完整性检查](final-integrity.json)。
''')
    schema=[]
    for group in ['obs','var']:
        schema.append('## '+group+' 全部字段\n\n'+table(['字段','类型','缺失数','不同值数'],[
            [k,v['dtype'],v['missing'],v['nunique_nonmissing']] for k,v in metadata[group].items()]))
    x=s['X']
    write('02-structure-report.md',f'''# 完整数据结构报告

{provenance}

## 矩阵与容器

{table(['项目','实际结果'],[
    ['n_obs',s['n_obs']],['n_vars',s['n_vars']],['X shape',x['shape']],
    ['X 存储类型',x['encoding']],['X data dtype',x['dtype']],
    ['存储条目/非零值',x['stored_entries']],['非零密度',f"{100*x['storage_density']:.6f}%"],
    ['隐式零',x['implicit_zeros']],['layers',f"容器存在，条目 {len(s['layers'])}"],
    ['raw',s['raw_present']],['uns/obsm/obsp','均为空'],
    ['存储值范围',[x['min_stored'],x['max_stored']]],
    ['NaN / Inf / 负值 / 非整数值',[x[k] for k in ['nan','infinite','negative','noninteger_finite']]],
    ['显式零 / 非规范稀疏块',[x['explicit_zero'],x['noncanonical_blocks']]],
    ['全零细胞',s['zero_expression_cells']],['全零基因',s['zero_expression_genes']],
    ['至少一个细胞表达的基因',s['n_vars']-s['zero_expression_genes']]])}

X 使用 CSC 编码：`data` 为 float32，`indices` 和 `indptr` 为 int32。全部存储值经扫描均为非负整数样式；与官方计数矩阵处理来源相符。
这不是因为 float32 就认定其已经归一化。逐细胞重算的 `ncounts`、`ngenes` 与全部 {s['n_obs']} 行提供值完全一致；线粒体百分比也在 1e-5 容差内全部一致。
逐基因 QC 的核对结果详见 `structure.json` 中 `provided_gene_qc_comparisons`。

逐基因 `ncells` 的全部 33694 项一致。`ncounts` 有 33693 项完全一致；唯一差异为 MT-CO3：
文件自带 21887124，float64 重算 21887122，相差 2（相对约 9.14e-8）。
对该列再次执行 SciPy float32 CSC 求和可准确复现 21887124，说明该差异与稀疏求和的 float32 精度有关。
未修改自带统计或表达值；后续计算建议使用 float64 统计累加。证据见 [精度复核](gene-count-rounding-review.json)。

以 32 个基因为一个 CSC 列块扫描数据，不创建完整稠密矩阵。只使用 O(细胞数) 或 O(基因数) 的统计向量。
本次审计进程峰值工作集约 {e['peak_process_working_set_mib']:.2f} MiB，耗时约 {e['elapsed_seconds']:.2f} 秒；这不是模型训练耗时。

{chr(10).join(schema)}

## 缺失与标识检查

obs/var 的全部字段无实际缺失；数值字段无 Inf；索引无缺失或空字符串。
存储的细胞索引重复数 {s['obs_duplicate_index_excess']}，存储的基因索引重复数 {s['var_duplicate_index_excess']}；`ensemble_id` 的 {s['n_vars']} 个值也无重复。
obs/var 的索引名称均为 None。这里证明的是文件内保存的标识唯一，不能反推上游从未处理过同名符号。

基因名示例：{', '.join(s['gene_symbol_examples'][:10])}。
13 个 `MT-` 前缀基因用于描述性线粒体 QC；8,656 个全零基因是检测结果，不是缺失值，尚未删除。
高线粒体比例等尾部统计见对照报告；不能把所有生物学极端状态自动判为技术错误。

完整证据：[结构 JSON](structure.json)、[全部元数据字段统计](metadata-profiles.json)、[HDF5 全路径清单](hdf5-inventory.json)、[执行资源记录](execution.json)。
''')
    counts=l['categories_from_guide_id']
    write('03-perturbation-label-report.md',f'''# 扰动标签统计报告

{provenance}

{table(['guide 追溯类别','实际细胞数'],[[k,v] for k,v in counts.items()])}

总计 {sum(counts.values())}。共有 {l['n_single_gene_targets']} 个单基因目标、{l['n_combination_conditions']} 个组合条件；
`perturbation` 实际有 {l['n_unique_observed_perturbation_labels']} 个不同标签，包括 control，因此非对照条件为 {l['n_unique_observed_perturbation_labels']-1} 个。
与原始 `perturbation` 的不一致数 {l['annotation_mismatches']}；与 `nperts` 的不一致数 {l['nperts_mismatches']}。
未知标签 {counts['unknown']}；`no_reads_found` 实际出现次数为 {counts['no_reads_found']}，不是将其合并到 NegCtrl 后得到的数值。

## 解析定义

按[官方 scPerturb 代码]({scperturb})，guide_id 的第一段定义目标；其中两个 NegCtrl 对应负对照，一个 NegCtrl 对应单基因，其余为双基因。
完整 `guide_id` 保留在旁表中。分号源自上游 `__`，不能将重复片段当成独立 guide。
`_1/_2` 后缀保留为构建体标识，不误算为额外目标。异常或不一致标签会进入单独报告，不静默修正。

实际共 {l['n_unique_observed_guide_id_labels']} 个不同完整 guide_id 标签。单目标的不同标签数分布为 {l['targets_by_n_guide_id_labels']}。
这些数量包含 A/B 放置方式及构建体标识，**不是独立 sgRNA 或生物重复数**。
[原作者 notebook]({author}) 的 cell 34 明确说明 Perturb-seq 主要采用每基因一个 guide；对应参考序列只用于注释核验，未用于模型或特征。
`single-target-summary.tsv` 同时提供文件中的标签数量、构建体 token 数量和作者参考序列数量；未覆盖的目标保留未确认。

## 单目标数量与 gemgroup

每目标细胞数：最少 {int(targets.n_cells.min())}，中位数 {targets.n_cells.median():.0f}，最多 {int(targets.n_cells.max())}。
全部 {len(targets)} 个单目标均覆盖 8 个 gemgroup；每个 gemgroup 都有主对照候选。
满足作者单细胞标记的单目标细胞共 {l['single_gene_author_flag_cells']} 个；每目标最少 {int(targets.n_cells_author_single_cell_flag.min())}。

{table(['每目标至少细胞数','原始满足目标数','满足作者标记后目标数'],[[k,l['targets_meeting_raw_cell_counts'][str(k)],l['targets_meeting_author_flag_cell_counts'][str(k)]] for k in [30,50,100,200,500]])}

以上只是覆盖统计，未据此决定保留目标。

## 明细文件

- [逐单目标统计](single-target-summary.tsv)：每目标细胞数、guide 标签数、gemgroup 数、分布集中度和注释覆盖。
- [全部条件统计](all-condition-summary.tsv)：包含每个单目标和组合条件。
- [条件×guide×gemgroup](condition-guide-gemgroup.tsv)：完整长表，可追溯每种标签的批次分布。
- [每个基因在单/组合中的分布](individual-target-by-class-and-gemgroup.tsv)：组合细胞会贡献给其中两个目标，不能将该表再次求和当成总细胞数。
- [类别×gemgroup](category-by-gemgroup.tsv)、[未知或冲突标签](unrecognized-or-discordant-labels.tsv)。
- `data/interim/norman2019-audit/cell-label-qc.tsv.gz`：保留全部细胞、原字段及新增审计标记，未做筛除；此旁表被 Git 忽略。
''')
    controlrows=[]
    for row in control_table.itertuples(index=False):
        controlrows.append([row.guide_id,row.n_cells,row.n_author_single_cells,
                            round(row.median_RNA_counts,1),round(row.median_detected_genes,1),round(row.median_mito_percent,3)])
    write('04-control-quality-report.md',f'''# 对照细胞质量审计报告

{provenance}

## 真正有明确 NegCtrl 标签的细胞

{table(['完整 guide_id','原始细胞数','作者单细胞标记数','RNA计数中位数','检出基因中位数','线粒体%中位数'],controlrows)}

全部显式 NegCtrl 共 {c['n_explicit_NegCtrl']} 个；`no_reads_found` 为 {c['n_no_reads_found']} 个。
scPerturb 虽有把 no_reads_found 映射为 control 的代码，但本文件并无该标签，不存在把它误混入本次对照统计的情况。

## 对照分层与推荐

1. **保守主对照候选：{c['n_primary_NegCtrl0_candidates']} 个。** 仅 `NegCtrl0_NegCtrl0`，满足 `good_coverage=True`、`number_of_cells=1`、标签一致、RNA计数为正且有限。
2. **扩展对照候选：{c['n_reliable_NegCtrl_candidates']} 个（包含上述主对照）。** 加入 NegCtrl10/NegCtrl11，使用相同标记规则；以后先检查对照类型效应，再用于敏感性分析。
3. **单独隔离审查：{c['n_author_exception_control_raw']} 个 NegCtrl1_NegCtrl0。** 其中满足作者标记的有 {c['n_author_exception_control_author_qc']} 个，但仍不纳入主/扩展候选。

原因：[原作者 notebook]({author}) cell 8 明确将 NegCtrl1_NegCtrl0 排除在其 control_targets 之外；当前证据不能确认其排除的具体生物学原因，不能编造为已证明的 off-target。
作者单细胞判定来自[原作者库]({library})第 203 行；`number_of_cells` 是其 guide 判定流程的一部分，不等于本项目重新证明单细胞或重新运行了双细胞检测。
本次候选标记仅为审计旁表，没有实际选择训练对照或拆分数据。

## gemgroup 支持

{table(['gemgroup','保守主对照候选','扩展对照候选'],[[g,c['primary_candidates_by_gemgroup'][g],c['reliable_candidates_by_gemgroup'][g]] for g in sorted(c['primary_candidates_by_gemgroup'])])}

全部 8 个 gemgroup 均有对照支持。gemgroup 是技术分组信息，不能称为 8 个独立生物学重复。

## 质量与字段含义

`obs.UMI_count` 是导入的 **guide UMI**，`read_count`、`coverage` 也来自 guide 注释；原作者库会将其改名为 guide_UMI_count 等。
RNA 测序深度应使用 X 的行和或 `ncounts`，不能用这个 guide UMI 字段替代。
全部 NegCtrl 中 {c['n_NegCtrl_failing_author_single_cell_flag']} 个不满足作者单细胞标记；它们保留并单独标记。

描述性尾部统计（不是最终筛除阈值）：

{table(['集合','线粒体比例>10%','>20%','RNA计数<1000'],[[name,v['mito_over_10_percent'],v['mito_over_20_percent'],v['RNA_counts_under_1000']] for name,v in c['descriptive_tails_not_filtering'].items()])}

主对照各 gemgroup 的完整 RNA计数、检出基因、线粒体比例分位数保存在 [control-audit.json](control-audit.json)。
额外明细：[对照 guide 汇总](control-guide-summary.tsv)、[对照 guide×gemgroup](control-guide-by-gemgroup.tsv)。

结论：存在足量、来源可追溯的保守对照候选；其数量和技术组覆盖支持下一阶段。但不声称已经证明每个候选细胞均无任何技术或生物学偏差。
''')
    guide_unmapped=targets.loc[targets.author_reference_distinct_protospacers.isna(),'target'].tolist()
    write('05-data-suitability.md',f'''# 第一版数据适用性分析

{provenance}

**结论：适合开展 K562、单基因 CRISPRa、条件平均响应的第一版研究；先完成注释和 QC 协议，不直接进入建模。**

| 问题 | 判断与真实证据 |
|---|---|
| 足够的单目标？ | {l['n_single_gene_targets']} 个，原始每目标 {int(targets.n_cells.min())}–{int(targets.n_cells.max())} 个细胞 |
| 足够的可靠对照？ | 保守主对照候选 {c['n_primary_NegCtrl0_candidates']} 个，8 组各 {min(c['primary_candidates_by_gemgroup'].values())}–{max(c['primary_candidates_by_gemgroup'].values())} 个 |
| 可按目标划分？ | 数量和技术组覆盖支持；所有 guide/位置/构建体变体必须随同目标分组，本次未划分 |
| 可研究未见扰动？ | 可以研究面板内基因的未见 CRISPRa 目标响应；105 个目标限制了结论强度，不代表任意基因或跨细胞系泛化 |
| 1000–2000 基因面板？ | {s['n_vars']-s['zero_expression_genes']} 个基因至少在一个细胞有表达，数量与 CPU 资源允许；面板尚未确定 |

## 必须在预处理前处理的注释问题

实际三个单目标标签不直接匹配 var：{', '.join(l['single_targets_missing_from_var'])}。
原作者提出 C19orf26→CBARP、C3orf72→FOXL2NB、KIAA1804→RP5-862P8.2。
RHOXF2/RHOXF2B 更复杂：作者指出该 guide 位于两者之间、对后者效应更强；这不是可以无条件套用的同义名替换。
见 [注释审查表](target-annotation-review.json)。原始标签均保留，所有映射尚未应用，也没有按效应挑选基因。

## 混杂与评价限制

- 8 个 gemgroup 均覆盖全部 105 个单目标，缓解目标只出现于一个技术组的问题；各目标组内数量仍不相等，需组内匹配对照。单目标最大 gemgroup 占比范围为 {targets.max_gemgroup_fraction.min():.3f}–{targets.max_gemgroup_fraction.max():.3f}。
- h5ad 没有独立 `batch`、`replicate` 或 `donor` 字段。不能将技术组、guide 标签或细胞重采样当成独立生物重复。
- 原作者说明每基因主要采用一个 guide。不同完整 guide_id 可能代表 A/B 放置方式、构建体或 barcode 变体，而不是独立 sgRNA；作者参考表未覆盖的单目标为 {guide_unmapped}。因此目标效应与 guide 特异效应仍可能混杂。
- 原始作者选择的扰动基因具有研究偏向；不能以这 105 个目标代表全基因组随机抽样。
- 单细胞转录组不提供对照与干预后的同一细胞配对，第一版应预测匹配背景下的平均响应。
- 本文件 `perturbation_type` 仅记作 CRISPR；CRISPRa 的结论来自原始论文、实验代码及来源元数据，不是从该字段单独推断。

## CPU 资源估计

全矩阵 float32 稠密展开约需 {s['n_obs']*s['n_vars']*4/2**30:.2f} GiB（仅单个矩阵，未含副本与中间量），应避免。
1000/2000 基因在全部细胞上的单个 float32 稠密数组约需 {s['n_obs']*1000*4/2**20:.1f}/{s['n_obs']*2000*4/2**20:.1f} MiB，
这只是算术估计，不是训练资源实测；实际仍应稀疏保存、分批取数，并优先条件级统计。
''')
    write('06-preprocessing-recommendations.md',f'''# 下一阶段预处理建议（尚未执行）

{provenance}

1. 固定原始文件 SHA256 与审计版本。保留原始 guide_id、perturbation、Ensembl ID，所有规范化字段只写新文件。
2. 先审查历史符号映射和 RHOXF2/RHOXF2B 的目标归属，记录批准的映射与不确定目标；不依据测试响应决定映射。
3. 讨论并冻结对照协议：优先 NegCtrl0_NegCtrl0 的作者单细胞标记候选，NegCtrl10/11 作为扩展敏感性集合，NegCtrl1_NegCtrl0 单独隔离；不得混入无 guide 读数细胞。
4. 先检查 guide 判定标记，再按 RNA 深度、基因检出和线粒体比例分布制定 QC。避免以统一高线粒体阈值不加分析地删除真实扰动表型；报告每目标、每技术组的筛除数量。
5. 初版仅考虑单目标；组合细胞另存审计记录。经批准后按规范化目标基因产生固定训练/验证/测试清单。同一目标所有 guide、位置和构建体变体必须同组。
6. 对照的拟合/评估用途也须登记；拟合高变基因、缩放、PCA、候选图时只允许训练端数据。未来使用组合数据时，含测试目标的组合也必须从训练中隔离。
7. 在上述协议确定后，才从训练允许数据中拟合 1000–2000 基因面板，覆盖经审查的扰动目标。8656 个全零基因目前仅为全文件描述统计；正式筛除规则也应在训练端拟合，不能用测试是否表达来决定面板。
8. 输出新稀疏 h5ad 或分块数据；归一化尺度、log1p 及条件均值定义写入 manifest。不覆盖 data/raw 原文件。
9. 预处理后核验每目标细胞数、对照覆盖、稀疏性、内存与分组互斥性，先验收，再开始基线阶段。

当前没有生成正式划分或基因面板，没有归一化表达、筛选差异表达基因、构图或训练。等待用户检查本轮报告后继续。
''')
    write('README.md',f'''# Norman 2019 下载与只读审计

{provenance}

本地实际矩阵：{s['n_obs']} × {s['n_vars']}；105 个单目标；保守主对照候选 {c['n_primary_NegCtrl0_candidates']} 个。

1. [下载与 MD5 校验](01-download-report.md)
2. [完整结构与异常检查](02-structure-report.md)
3. [扰动标签统计](03-perturbation-label-report.md)
4. [对照细胞质量审计](04-control-quality-report.md)
5. [数据适用性](05-data-suitability.md)
6. [下一阶段预处理建议](06-preprocessing-recommendations.md)

机器可读总表：structure.json、label-summary.json、control-audit.json、final-integrity.json。
逐细胞/逐基因审计旁表在 data/interim/norman2019-audit/，原始文件和旁表均被 Git 忽略。
已知限制：NegCtrl1_NegCtrl0 的作者排除原因尚未确证；历史基因符号与 RHOXF2B 归属需审查；没有独立生物重复标签。
''')
    print('Rendered six reports and index')


if __name__=='__main__':
    main()
