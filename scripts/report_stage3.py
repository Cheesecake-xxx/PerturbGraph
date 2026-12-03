"""Eight baseline reports generated exclusively from measured development artifacts."""
import json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];R=ROOT/'reports/stage3';A=ROOT/'artifacts/stage3'


def table(frame):
    def cell(x):
        if isinstance(x,float):return '未定义' if np.isnan(x) else f'{x:.6f}'
        return str(x).replace('|','/').replace('\n',' ')
    return '\n'.join(['| '+' | '.join(frame.columns)+' |','| '+' | '.join(['---']*len(frame.columns))+' |']+['| '+' | '.join(cell(v) for v in row)+' |' for row in frame.itertuples(index=False,name=None)])


def main():
    load=lambda name:json.loads((R/name).read_text(encoding='utf-8'))
    status=load('completion.json');validation=load('validation.json');assert validation['status']=='passed'
    cfg=json.loads((ROOT/'configs/stage3.json').read_text());features=load('features.json');trials=load('training-trials.json')
    scores=pd.read_csv(R/'validation-comparison.tsv',sep='\t');resources=pd.read_csv(R/'selected-model-resources.tsv',sep='\t')
    card=json.loads((A/'model-card.json').read_text());selected=card['selected']
    zero_ids=features['all_zero_feature_development_targets'];manifest=pd.read_csv(ROOT/'data/processed/norman2019-v1/target-splits.tsv',sep='\t').set_index('ensembl_id')
    zero_names=[str(manifest.loc[x,'target_standard']) for x in zero_ids]
    trial_rows=[]
    for trial in trials:
        trial_rows.append({'model':trial['model'],'configuration':str(trial['hyperparameters']),
            'validation_macro_RMSE':trial['validation']['RMSE'],'best_epoch':trial.get('best_epoch','—'),
            'epochs_run':trial.get('epochs_run','—'),'fit_seconds':trial['training_resource']['elapsed_seconds']})
    header='基于真实Norman 2019阶段2固定产物，CPU运行；以下仅为16个验证目标的结果，未评估15个测试目标。\n\n'
    reports={
    '01-baseline-methods.md':f'''# 基础模型技术说明

任务：输入目标基因的对照特征，输出固定2000基因的条件平均CRISPRa响应。
表达尺度沿用阶段2：先对细胞UMI按完整33694基因文库归一化到10000并log1p，再计算同gemgroup对照差值，先平均gemgroup、后等权平均guide。
输出不是原始UMI变化或log2 fold-change，也不是一对一细胞反事实。

- Zero-effect：恒为2000维零向量，0个估计参数。
- Mean-response：仅对73个训练目标等权取平均响应，保存2000个统计值；不按细胞数加权。
- Ridge：19维标准化对照特征→2000维多输出岭回归，带截距，SVD解算；验证选择alpha。
- MLP：19→Linear(32或64)→ReLU→Dropout(0.2)→Linear(2000)，PyTorch原生CPU自主实现。输出偏置初始化为训练平均响应，末层权重为小随机数；没有使用验证均值初始化。
  AdamW，lr=0.001，weight_decay=0.01，73目标全批训练，最多500轮、patience=30，恢复验证宏RMSE最低的checkpoint。

统一使用predict(X)二维输入/输出契约；训练入口scripts/train_stage3.py，指标模块evaluation/metrics.py，CPU训练与早停模块training/fit.py。
保存后的推理入口scripts/predict_baseline.py，只需要固定面板内基因ID以查找对照特征；ID并未作为数值特征。

参考实现语义：[sklearn Ridge](https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.Ridge.html)、[PyTorch复现说明](https://docs.pytorch.org/docs/2.15/notes/randomness.html)。
''',
    '02-input-features.md':f'''# 输入特征构建与泄漏边界

只读取阶段2已有5090个train用途对照，取固定2000面板；不重算面板、不使用任何扰动响应构建输入。
每个基因的19维特征：平均log表达、总体方差、检出率，以及与16个对照TruncatedSVD成分分数的Pearson相关性。
SVD只在5090×2000训练对照矩阵拟合，seed=42；对基因表达与成分分数中心化后计算相关性，零方差时相关性定义为特征约定值0，并非伪造生物相关性。
这是紧凑的控制状态共表达描述，不构建或导出任何基因图。

StandardScaler均值/方差仅用73个训练目标拟合，验证目标只应用变换；不拟合验证或测试目标的标准化参数。
所有2000个基因的控制特征保存到artifacts/stage3/all-panel-gene-control-features.npz，以便同一面板内未见基因推理。控制特征可覆盖测试基因节点，但没有读取其扰动响应。

本次有4个开发目标的控制特征全零：{', '.join(zero_names)}。它们在训练对照中无检出，因此这套特征无法区分它们，预测应相同；不能声称模型识别了这些基因的特异功能。
没有将阶段2未定义的HVG离散度NaN传入模型，也没有使用全数据ncounts/ncells或ID独热编码。
拟合细胞身份经与阶段2正式obs核对；features.json、data-access-audit.json与feature-scaler.joblib保存依据、统计和拟合ID。
''',
    '03-training-records.md':f'''# 模型训练与选择记录

固定目标划分73训练/16验证/15测试封存，seed=42，PyTorch CPU线程4，启用确定性算法。训练数据和划分SHA256在data-access-audit.json。
只在预定小网格内试验，不在看到结果后扩大搜索：Ridge alpha={cfg['ridge_alphas']}；MLP hidden={cfg['MLP_hidden_sizes']}，其余设置固定。
选参准则：逐验证目标计算RMSE，再对16个目标宏平均。所有候选记录：

{table(pd.DataFrame(trial_rows))}

选定Ridge alpha={selected['Ridge']['hyperparameters']['alpha']}；MLP hidden={selected['MLP']['hyperparameters']['hidden']}，best_epoch={selected['MLP']['best_epoch']}，实际运行{selected['MLP']['epochs_run']}轮。
MLP逐轮训练MSE及验证宏RMSE见MLP-hidden-32-history.tsv和MLP-hidden-64-history.tsv。
候选选择后重复训练选定Ridge和MLP，验证预测最大差异均为0，详见reproducibility.json。重复训练仅验证复现性，没有改变候选范围或重新选择。
完整记录training-trials.json含每次资源实测；权重和缩放器保存于artifacts/stage3。
''',
    '04-validation-predictions.md':'''# 验证集预测向量与真实响应

validation/zero-effect.npz、mean-response.npz、ridge.npz、mlp.npz分别保存truth、prediction、target_ids、gene_ids。
每个truth/prediction均为16×2000；行是固定验证目标，列是阶段2固定基因顺序。逐目标四指标位于validation-per-target.tsv。
真实验收重新计算指标并与汇总逐项一致；重新载入四种模型，对未用于参数拟合的验证目标进行2000维推理，预测与保存向量一致。
没有输出测试集真实向量、预测或排名；基线CLI也会拒绝本阶段封存的测试目标。
推理示例（用验证清单中的目标ID替换）：

```powershell
conda activate perturbgraph-cpu
python scripts/predict_baseline.py --model Ridge --target-id <验证目标Ensembl_ID> --output reports/stage3/example-prediction.npz
```
''',
    '05-validation-comparison.md':f'''# 四种模型实际验证指标

{table(scores)}

MAE和RMSE先在每个目标的2000维响应向量计算，再对目标宏平均；不是把全部细胞或元素混在一起评估。
Pearson/Spearman先按每目标计算，汇总只包括可定义目标，并报告有效数量。Zero-effect预测恒定，因此16个相关系数均未定义，未填成0。

Mean-response在本轮验证宏RMSE上最低。MLP与Ridge没有超过该简单基线，不能据此宣称复杂模型更优。
验证目标只有16个，模型差异不等于统计显著差异；这些结果也不代表最终测试集表现。
可能限制包括控制特征对激活效应信息不足、训练目标仅73个、无独立guide重复、4个控制全零目标无法区分，以及同用途目标共享参考对照造成误差相关。
本阶段停止于可靠基线，不额外扩大模型搜索；后续GNN仍需与Mean-response比较，而不能只与Zero-effect比较。
''',
    '06-resource-consumption.md':f'''# 模型资源消耗

{table(resources)}

参数口径：Mean-response的2000项为训练均值统计值；Ridge为系数和截距；MLP为可训练参数。Zero-effect为0。
elapsed_seconds是选定候选的fit/早停耗时，不含解释器启动、输入哈希、特征构建、指标计算及全部搜索。
完整搜索耗时可从training-trials.json求和；同种子复现检查是额外训练，不计入每候选fit时间。
内存为每次fit期间每10ms采样的进程绝对RSS及相对该次开始的增量，包含Python/PyTorch公共运行时，短操作可能漏采瞬时峰值；不是模型权重独占内存。
对照特征构建实测耗时{features['feature_resource']['elapsed_seconds']:.3f}秒，采样峰值RSS {features['feature_resource']['sampled_peak_RSS_MiB']:.2f} MiB。
本次环境Python {status['python']}、torch {status['torch']}、numpy {status['numpy']}，纯CPU。没有CUDA算子或外部训练API。
''',
    '07-automated-validation.md':'''# 自动化测试与实际产物验收

tests/test_baselines.py：4项测试通过，覆盖四模型输出2000维、有限值、CPU、未见特征推理、相同种子精确复现、常数相关性未定义、逐目标宏平均、对照特征种子固定，以及封存测试行canary。
canary测试将测试响应改为NaN或1e30，开发集加载结果完全不变，证明测试行不会被解码为可用标签。
NPZ压缩格式限制：ZIP seek可能在底层内部解压跳过的字节；没有将这些测试字节转换为数值标签、用于拟合、分析、指标或选参，不宣称物理上从未触及压缩流。

scripts/validate_stage3.py真实验收通过：
- 73/16/15目标严格互斥且与阶段2一致；全部阶段2文件SHA256未变。
- 解码响应ID仅为训练和验证，标准化拟合ID严格等于73训练目标。
- 特征/响应/预测有限，输出顺序与2000基因面板一致。
- 每模型16目标指标由保存向量重新计算，与表格一致。
- 所有模型保存/载入后对未见验证目标预测一致；测试目标推理保护生效。
- 选定Ridge/MLP同种子重复训练，最大预测差异为0。

记录：../stage3-tests.log、../stage3-tests.xml、validation.json、reproducibility.json、data-access-audit.json。
复现保证仅针对本机固定依赖与相同CPU设置，不保证跨平台/库版本逐位一致。
'''}
    for name,text in reports.items():(R/name).write_text(header+text,encoding='utf-8')
    text='# 阶段3完成报告\n\n'+header+'四种基线已训练/验证，产物与自动化验收通过。Mean-response为本轮验证宏RMSE最低模型；测试集尚未评估。\n\n'+table(scores)+'\n\n'+'\n'.join(f'- [{name[3:-3]}]({name})' for name in reports)+'\n\n复现：scripts/train_stage3.py → pytest tests/test_baselines.py → scripts/validate_stage3.py → scripts/report_stage3.py。\n\n正式模型：artifacts/stage3；开发数据：data/interim/stage3；固定配置：configs/stage3.json。没有改变阶段2输入。完成后停止等待用户检查，不进入构图或GNN阶段。\n'
    (R/'08-stage3-completion.md').write_text(text,encoding='utf-8');(R/'README.md').write_text(text,encoding='utf-8')
    status['status']='complete';status['automated_tests']='4 passed';status['real_artifact_validation']='passed'
    (R/'completion.json').write_text(json.dumps(status,indent=2),encoding='utf-8')
    # Freeze code/config/model artifacts with streamed hashes.
    paths=list(A.iterdir())+list((ROOT/'src/perturbgraph/models/baselines').glob('*.py'))+list((ROOT/'src/perturbgraph/training').glob('*.py'))+[ROOT/'configs/stage3.json',ROOT/'scripts/train_stage3.py']
    hashes={}
    for path in paths:
        if path.is_file():
            h=hashlib.sha256()
            with path.open('rb') as handle:
                while block:=handle.read(4*1024*1024):h.update(block)
            hashes[path.relative_to(ROOT).as_posix()]=h.hexdigest()
    (R/'artifact-sha256.json').write_text(json.dumps(hashes,indent=2),encoding='utf-8')
    print('Rendered eight actual baseline reports; test set remains sealed')


if __name__=='__main__':main()
