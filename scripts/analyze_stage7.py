"""Post-hoc frozen-model analysis. Test results are read only; no test inference."""
from pathlib import Path
import sys,json,os
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache/matplotlib'))
import numpy as np
import pandas as pd
import torch
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from contextlib import contextmanager
from stage6B_common import read_json, protected_snapshot, load_model
from perturbgraph.evaluation.holdout import file_sha256,write_json,assert_frozen_files
from perturbgraph.training.gnn_inputs import load_graphsage_inputs
from perturbgraph.training.graph_fit import state_sha256

OUT=ROOT/'reports/stage7'
MODELS=['Zero-effect','Mean-response','Ridge','MLP','Full Signed GraphSAGE','No-Graph','Positive-only GraphSAGE']

def save(name,obj):write_json(OUT/name,obj)
def tsv(name,df):df.to_csv(OUT/name,sep='\t',index=False)
def mdtable(df):
    def f(v):return '未定义/不适用' if pd.isna(v) else f'{v:.6f}' if isinstance(v,(float,np.floating)) else str(v)
    return '\n'.join(['| '+' | '.join(df.columns)+' |','| '+' | '.join(['---']*len(df.columns))+' |']+['| '+' | '.join(f(v) for v in row)+' |' for row in df.itertuples(index=False,name=None)])

@contextmanager
def zero_output(module):
    handle=module.register_forward_hook(lambda _m,_args,output:torch.zeros_like(output))
    try:yield
    finally:handle.remove()

def snapshots():
    result=protected_snapshot()['sha256']
    result.update(read_json(ROOT/'reports/stage6B/artifact-sha256.json'))
    assert_frozen_files(ROOT,result)
    return result

def main():
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'figures').mkdir(exist_ok=True)
    # Deny even saved test truth: stage 7 consumes predictions/metrics, not labels.
    denied={'target-responses.npz','guide-gemgroup-responses.npz','cells-panel.h5ad','NormanWeissman2019_filtered.h5ad','test-truth.npz'}
    def guard(event,args):
        if event=='open' and isinstance(args[0],(str,bytes)):
            path=Path(os.fsdecode(args[0]))
            if path.name in denied:raise PermissionError('Stage7 cannot open expression or test-label archives')
    # Old test-truth is integrity-checked as opaque bytes BEFORE installing label guard.
    before=snapshots();save('legacy-before.json',before)
    sys.addaudithook(guard)
    # Full report text is reviewed and archived by path/hash, without loading expression data.
    reviewed=[]
    for stage in ['2','3','4','4_5','5','6','6B']:
        for p in sorted((ROOT/f'reports/stage{stage}').glob('*.md')):
            content=p.read_text(encoding='utf-8');reviewed.append({'path':p.relative_to(ROOT).as_posix(),'sha256':file_sha256(p),'characters':len(content)})
    save('reviewed-reports.json',{'reports':reviewed,'phase0':'CPU constraints from conversation; no standalone stage0 report exists','historical_stage1':'Existing data audit and environment provenance retained in source reports'})
    freeze=read_json(ROOT/'reports/stage6B/freeze.json');inputs=load_graphsage_inputs(ROOT)
    torch.set_num_threads(4);torch.use_deterministic_algorithms(True)
    meta=pd.read_csv(ROOT/'data/processed/norman2019-v1/graphs/gene_nodes.tsv',sep='\t')
    val=inputs.targets.loc[inputs.targets.split.eq('validation')].merge(meta[['gene_id','pearson_degree']],left_on='ensembl_id',right_on='gene_id',validate='one_to_one').sort_values('ensembl_id')
    cases=[]
    for mask in [val.pearson_degree.eq(0),val.pearson_degree.gt(0)]:cases.append(val.loc[mask].iloc[0].ensembl_id)
    cases.append(val.loc[val.target_standard.eq('PTPN13')].iloc[0].ensembl_id)
    cases=list(dict.fromkeys(cases))
    save('locked-explanation-plan.json',{'split':'validation only','case_ids':cases,'case_rule':'First Ensembl ID in isolated and nonisolated validation strata, plus prespecified PTPN13; never selected by prediction error','seeds':[17,29,43,71,101],'features':list(inputs.feature_names),'reference':'standardized feature zero = frozen training-target mean, not zero RNA','methods':['single target feature replacement','single node feature column replacement','temporary zeroing of self/positive/negative/global module outputs'],'test_inference':False,'architecture_changes':False,'source_sha256':file_sha256(Path(__file__))})
    registry=[e for e in freeze['registry'] if e['graph_mode']=='full_signed']
    ids=val.ensembl_id.tolist();positions=[inputs.gene_ids.index(g) for g in ids];x=inputs.node_features[positions]
    case_positions=[ids.index(g) for g in cases]
    feature_rows=[];branch_rows=[];local=[];reference_rows=[]
    for entry in registry:
        model,graph,_=load_model(entry,inputs);model.eval();old=state_sha256(model)
        with torch.inference_mode():
            base=model(inputs.node_features,graph,x).numpy()
            with np.load(ROOT/entry['validation_predictions'],allow_pickle=False) as a:
                order=[a['target_ids'].tolist().index(g) for g in ids]
                np.testing.assert_array_equal(base,a['prediction'][order])
            deltas=[]
            for j,name in enumerate(inputs.feature_names):
                changed=x.clone();changed[:,j]=0
                effect=base-model(inputs.node_features,graph,changed).numpy();deltas.append(effect[case_positions])
                feature_rows.append({'seed':entry['seed'],'path':'target_condition','feature':name,'mean_abs_prediction_change':float(abs(effect).mean())})
                changed_nodes=inputs.node_features.clone();changed_nodes[:,j]=0
                effect_nodes=base-model(changed_nodes,graph,x).numpy()
                feature_rows.append({'seed':entry['seed'],'path':'node_context','feature':name,'mean_abs_prediction_change':float(abs(effect_nodes).mean())})
            local.append(np.stack(deltas,axis=1))
            modules={'self':model.graph_layer.self_transform,'positive':model.graph_layer.positive_transform,'negative':model.graph_layer.negative_transform,'global_condition':model.condition_encoder}
            for name,module in modules.items():
                with zero_output(module):effect=base-model(inputs.node_features,graph,x).numpy()
                for i,gene in enumerate(ids):
                    branch_rows.append({'seed':entry['seed'],'target_id':gene,'branch':name,'mean_abs_prediction_change':float(abs(effect[i]).mean()),'max_abs_prediction_change':float(abs(effect[i]).max())})
            reference=base-model(inputs.node_features,graph,torch.zeros_like(x)).numpy()
            reference_rows.append({'seed':entry['seed'],'full_target_reference_mean_abs_change':float(abs(reference).mean())})
        assert old==state_sha256(model)
    features=pd.DataFrame(feature_rows);branches=pd.DataFrame(branch_rows)
    tsv('feature-effects.tsv',features);tsv('branch-effects.tsv',branches);tsv('whole-condition-reference.tsv',pd.DataFrame(reference_rows))
    fsum=features.groupby(['path','feature']).mean_abs_prediction_change.agg(['mean','std']).reset_index();tsv('feature-effect-summary.tsv',fsum)
    bsum=branches.groupby(['branch','seed']).mean_abs_prediction_change.mean().reset_index();tsv('branch-seed-summary.tsv',bsum)
    np.savez_compressed(OUT/'local-feature-response-differences.npz',difference=np.stack(local),seed=np.array([e['seed'] for e in registry]),target_ids=np.array(cases),gene_ids=np.array(inputs.gene_ids),feature_names=np.array(inputs.feature_names))
    local_rows=[]
    for k,gene in enumerate(cases):
        values=np.stack(local)[:,k]
        for j,name in enumerate(inputs.feature_names):local_rows.append({'target_id':gene,'target_symbol':val.set_index('ensembl_id').loc[gene,'target_standard'],'feature':name,'mean_abs_effect':float(abs(values[:,j]).mean()),'seed_SD_of_mean_abs_effect':float(abs(values[:,j]).mean(axis=1).std(ddof=1))})
    tsv('local-explanations.tsv',pd.DataFrame(local_rows))
    performance=[];errors=[];reliability=[];pairwise=[]
    mapping={'Signed GraphSAGE':'Full Signed GraphSAGE','Positive-only':'Positive-only GraphSAGE'}
    for split in ['validation','test']:
        if split=='test':
            macro=pd.read_csv(ROOT/'reports/stage6B/test-run-macro.tsv',sep='\t');err=pd.read_csv(ROOT/'reports/stage6B/test-per-target-annotated.tsv',sep='\t')
        else:
            macro=pd.concat([pd.read_csv(ROOT/'reports/stage6/baseline-macro.tsv',sep='\t'),pd.read_csv(ROOT/'reports/stage6/seed-macro-metrics.tsv',sep='\t')],ignore_index=True)
            err=pd.concat([pd.read_csv(ROOT/'reports/stage6/baseline-per-target.tsv',sep='\t'),pd.read_csv(ROOT/'reports/stage6/validation-per-target.tsv',sep='\t')],ignore_index=True)
        macro['model']=macro.model.replace(mapping);err['model']=err.model.replace(mapping)
        macro['split']=split;err['split']=split;performance.append(macro);errors.append(err)
        arrays={}
        for model_name in MODELS:
            entries=[e for e in freeze['registry'] if e['model']==model_name];stack=[];target_order=None
            for e in entries:
                p=ROOT/(f"reports/stage6B/predictions/{e['run']}.npz" if split=='test' else e['validation_predictions'])
                with np.load(p,allow_pickle=False) as a:
                    if target_order is None:target_order=sorted(a['target_ids'].tolist())
                    order=[a['target_ids'].tolist().index(g) for g in target_order];stack.append(a['prediction'][order])
            stack=np.stack(stack)
            if len(stack)>1:
                spread=stack.std(axis=0,ddof=1)
                for i,gene in enumerate(target_order):reliability.append({'split':split,'model':model_name,'target_id':gene,'mean_gene_prediction_seed_SD':float(spread[i].mean()),'p95_gene_prediction_seed_SD':float(np.quantile(spread[i],.95))})
            arrays[model_name]=stack.mean(axis=0) # descriptive distance only, not a new evaluated ensemble
        for a in MODELS:
            for b in MODELS:pairwise.append({'split':split,'model_a':a,'model_b':b,'mean_abs_prediction_difference':float(abs(arrays[a]-arrays[b]).mean())})
    performance=pd.concat(performance,ignore_index=True);errors=pd.concat(errors,ignore_index=True)
    tsv('combined-run-metrics.tsv',performance);tsv('combined-target-errors.tsv',errors);tsv('prediction-seed-disagreement.tsv',pd.DataFrame(reliability));tsv('intermodel-prediction-distance.tsv',pd.DataFrame(pairwise))
    summary=performance.groupby(['split','model'],sort=False)[['MAE','RMSE','Pearson','Spearman']].agg(['mean','std']).reset_index();summary.columns=['_'.join(filter(None,c)) for c in summary.columns];tsv('performance-summary.tsv',summary)
    fig,axes=plt.subplots(1,2,figsize=(13,4),constrained_layout=True)
    for ax,split in zip(axes,['validation','test']):
        g=summary.loc[summary.split.eq(split)].set_index('model').reindex(MODELS)
        ax.bar(range(7),g.MAE_mean,color=['gray']*4+['teal','orange','green']);ax.errorbar(range(4,7),g.MAE_mean.iloc[4:],yerr=g.MAE_std.iloc[4:],fmt='none',color='black',capsize=3)
        ax.set_xticks(range(7),MODELS,rotation=35,ha='right',fontsize=8);ax.set_title(split+' macro MAE; SD over 5 seeds');ax.set_ylim(bottom=0)
    fig.savefig(OUT/'figures/performance.png',dpi=180);plt.close(fig)
    for name,column in [('target-error-distribution','target'),('seed-variation','seed')]:
        fig,axes=plt.subplots(1,2,figsize=(13,4),constrained_layout=True)
        for ax,split in zip(axes,['validation','test']):
            frame=errors if column=='target' else performance
            if column=='target':frame=frame.groupby(['split','model','target_id'],as_index=False).MAE.mean()
            values=[frame.loc[frame.split.eq(split)&frame.model.eq(m),'MAE'].dropna().to_numpy() for m in MODELS]
            ax.boxplot(values,tick_labels=MODELS,showfliers=True);ax.tick_params(axis='x',rotation=35,labelsize=8);ax.set_title(split+(' per-target MAE (seed mean)' if column=='target' else ' per-run MAE'));ax.set_ylabel('MAE')
        fig.savefig(OUT/f'figures/{name}.png',dpi=180);plt.close(fig)
    inventory=[]
    for p,digest in before.items():
        if p.startswith(('artifacts/','configs/','src/','data/processed/norman2019-v1/graphs/')):inventory.append({'path':p,'sha256':digest})
    save('artifact-inventory.json',{'files':inventory,'default_model_selection':'No new selection; all frozen models retained','test_policy':'permanently retired from development'})
    render(summary,fsum,bsum,pd.DataFrame(local_rows),val,cases)
    # Recheck every old artifact except label archive bytes which remain blocked.
    checked=0
    for path,digest in before.items():
        if Path(path).name in denied:continue
        assert file_sha256(ROOT/path)==digest,path;checked+=1
    save('validation.json',{'status':'passed','old_artifacts_checked':checked,'model_weights_unchanged':True,'explanation_seeds':5,'validation_targets_explained':16,'test_model_forward_calls':0,'test_labels_decoded':0,'explanation_features_finite':bool(np.isfinite(features.mean_abs_prediction_change).all()),'branches_finite':bool(np.isfinite(branches.mean_abs_prediction_change).all()),'all_reference_validation_predictions_exact':True,'cases_prespecified':cases})
    paths=[p for p in OUT.rglob('*') if p.is_file() and p.name!='artifact-sha256.json']+[Path(__file__)]
    save('artifact-sha256.json',{p.relative_to(ROOT).as_posix():file_sha256(p) for p in sorted(paths)})
    print(read_json(OUT/'validation.json'))

def render(summary,features,branches,local,val,cases):
    prefix='本阶段不训练、调参、改变架构或图。测试仅整理阶段6B既有预测/指标，解释只在验证目标运行；结果是模型计算敏感性，不是生物因果贡献。\n\n'
    reports={
    '01-performance.md':'# 模型性能综合报告\n\n'+prefix+mdtable(summary)+'\n\n![模型比较](figures/performance.png)\n\n![目标误差](figures/target-error-distribution.png)\n\n![种子波动](figures/seed-variation.png)\n\n目标误差图先在种子间平均同一目标MAE，再展示16/15目标的分布，不能将种子当额外生物样本。GNN未超过Mean-response。所有具体数值来自既有运行，不重新选择模型。',
    '02-feature-contributions.md':'# 特征贡献分析\n\n'+prefix+mdtable(features)+'\n\n19维为对照均值、方差、检出率和16个对照SVD相关。分别在目标条件输入和全部节点的一列替换标准化值0（冻结训练目标均值），其余输入固定。统计2000输出平均绝对变化，五个种子全部报告。这是单变量参考替换敏感性，不是可加性归因；特征相关、参考可能离开数据流形，不能比较为生物作用强弱。两个路径分别变化，避免混淆目标条件与静态节点上下文。',
    '03-signed-channels.md':'# 正负消息与自身/全局分支\n\n'+prefix+mdtable(branches)+'\n\n对同一已训练Full模型临时将对应模块输出置零，保留偏置、其余分支及权重；hook总在finally移除。这是推理干预，不修改架构或保存模型；不同于阶段6A重新训练的消融。全局分支置零的是编码向量，不等于输入19维全零。mean_abs_prediction_change度量依赖程度，不代表改善误差或可靠因果机制；ReLU交互使分支变化不可相加。负相关不是抑制调控。',
    '04-local-explanations.md':'# 局部预测解释\n\n'+prefix+'案例在实验前按Ensembl排序选择验证孤立/非孤立各首例，并指定PTPN13，不按误差或测试表现挑选。\n\n'+mdtable(val.loc[val.ensembl_id.isin(cases),['target_standard','ensembl_id','pearson_degree']])+'\n\n'+mdtable(local.sort_values('mean_abs_effect',ascending=False).groupby('target_id',sort=False).head(5))+'\n\n每案例的完整19维×2000输出差值、五种子保存在local-feature-response-differences.npz；正负差值定义为原预测减参考替换预测，不是SHAP或Integrated Gradients，不满足完备性。表中只展示每例影响幅度最高5项，完整表不删减。',
    '05-reliability.md':'# 模型可靠性\n\n'+prefix+'prediction-seed-disagreement.tsv保留各验证/测试目标、各基因预测的五种子样本SD均值及95分位；这里只从保存预测计算，不做测试校准。种子分歧仅反映初始化/优化敏感性，不是经校准的置信区间，不涵盖数据噪声或模型偏差；低分歧也可能一致预测错误。\n\nintermodel-prediction-distance.tsv比较七种模型的预测差异，图模型使用种子平均向量仅作距离描述，不评价或选择新集成模型。孤立分层复用阶段6A isolation-summary.tsv及阶段6B isolation-summary.tsv：验证12/4、测试10/5，组别构成不同，不能归因于图连通性的因果作用。\n\n四个零特征目标FOXF1、HOXA13、MAP2K6为训练目标，PTPN13为验证目标，不在测试15目标中。条件描述相同且孤立，无法区分条件；作为输出节点也被共享模型预测同值。该限制未被全局条件解决。',
    '06-applicability.md':'# 适用范围\n\n固定K562、Norman2019 CRISPRa、单目标、同一2000基因面板和对照状态下的条件平均log1p标准化表达变化研究。不能声称预测单细胞反事实、CRISPRi、组合干预、剂量变化、其他细胞系或临床疗效；面板外目标没有直接输入契约。\n\nGNN没有超过训练均值基线；接口可接受未见目标特征不等于泛化已有效。强制保留低表达目标、图孤立、特征不可识别、技术分组混杂、缺少独立生物重复限制解释。测试已退休，后续不能借测试误差开发模型。',
    '07-model-card.md':'# 最终模型卡\n\n模型族：Zero、Mean-response、Ridge、MLP及Full/No-Graph/Positive-only GraphSAGE。所有版本和权重路径/SHA在artifact-inventory.json；不覆盖或重新选择任何模型。图模型19→32，单层正负归一化与self分支，19→16全局条件，48→32→1共享解码，分配5665参数；禁用分支有效训练参数3617/4641。\n\n训练73目标，验证16，最终测试15。MAE/RMSE逐目标等权；相关在可定义目标上平均并保留有效数量。图模型报告全部五种子，不择优。Mean-response验证MAE0.030056、测试0.033154；Full分别0.032513、0.035721，不能包装GNN优势。\n\n输入：冻结Scaler变换后的19维特征、固定基因顺序、正负稀疏通道；输出[B,2000]平均log表达差。没有目标ID embedding。载入时必须根据checkpoint provenance.graph_mode调用graph_ablation选择原图视图，并校验gene_ids和input_sha256；基线使用原float64标准化路径。现有接口与源码在artifact-inventory.json登记。用途仅课程/研究；输出未校准，不作生物因果或临床判断。',
    '08-data-card.md':'# 数据卡\n\nNormanWeissman2019_filtered.h5ad，scPerturb v1.4，Zenodo13350497；原始111445×33694，K562 CRISPRa。来源、原论文及许可原证据沿用data/manifests/norman2019.json、docs/norman2019-verification.md和reports/data-audit，未重新推断许可。\n\n阶段2QC后正式54243×2000；104目标固定73/16/15。主要对照为原作者设计支持的NegCtrl0/10/11组合，排除NegCtrl1；no_reads_found不能当可靠阴性对照。5090训练用途对照用于HVG/SVD/构图。全基因文库归一到10000再log1p，不对面板二次归一。目标×guide×gemgroup先减匹配对照，gemgroup后guide等权汇总。guide不是独立生物重复。\n\n历史名保留稳定Ensembl映射；RHOXF2/RHOXF2B歧义目标排除。2000面板含104强制靶点及训练对照HVG，4个强制目标对照零表达。批次×对照类型中心化，Pearson|r|≥0.1、K12 union与12次分层稳定性筛选后4596无向边（3917正/679负），1185孤立。不是因果网络。详见阶段2/4方法和数据审计原文。',
    '09-course-report.md':'# 生物信息学课程报告素材\n\n题目：基于对照共表达图与全局条件编码的单细胞CRISPRa响应预测：CPU可复现实验及负结果分析。\n\n摘要：从真实K562单细胞扰动数据构建固定2000基因、104单目标的条件平均响应任务，按靶点划分73/16/15，避免随机细胞拆分。仅训练用途对照构建稀疏带符号共表达图，自主实现单层Signed GraphSAGE与共享全局条件解码。在冻结的五种子实验和最终测试中，Full未超过Mean-response；负结果提示图先验、有限条件样本及输入可识别性需要审慎评估。\n\n方法：引用数据卡的归一化/层次汇总、模型卡的架构、阶段6A固定MSE/AdamW/验证MAE早停和三种图模式。所有超参数与权重测试前冻结。结果：使用01报告及performance-summary.tsv原值、三张图、逐目标和种子表，不编造显著性或因果结论。解释：使用02～04的参考替换和推理分支干预，说明模型依赖而非真实调控。\n\n讨论：仅73监督条件；2000输出不是2000独立样本；对照相关不能代替干预机制；多数靶点孤立；四个零特征条件及输出不可识别；验证与测试目标构成不同；五种子SD不等于生物置信区间。结论：完整CPU科研流程可运行且可复核，但本轮未证实GNN额外价值。\n\n资料引用入口：原始论文/数据许可依据见数据来源清单；GraphSAGE与signed模型原论文见阶段5方法报告。课程写作应引用这些原始来源，不将本项目方法包装为全新算法。软件部分只描述已实现模块，不虚构前后端成果。',
    '10-stage7-completion.md':'# 阶段7完成报告\n\n'+prefix+'已整理七种模型的验证/最终测试指标、目标误差图、种子波动图；完成五个冻结Full checkpoint在16验证目标上的双路径19特征参考替换及self/正/负/全局分支干预，保留全部数值及预定案例的逐基因差值。\n\n已生成可靠性分析、模型卡、数据卡、课程材料及版本制品索引。数值验收与旧产物完整性见validation.json，全部输出校验见artifact-sha256.json。既有模型、图、预处理器、预测与训练记录保持不变。测试只整理既有结果，不重新测试、调参或校准。阶段7结束，停止等待检查。'}
    branch_overview=branches.groupby('branch').mean_abs_prediction_change.agg(['mean','std']).reset_index()
    reports['03-signed-channels.md']+='\n\n五种子汇总（先在16验证目标平均，再在种子汇总）：\n\n'+mdtable(branch_overview)+'\n\nself及全局条件的干预幅度较大，正/负消息也有非零影响；这说明计算依赖，不是模型有效性排序。各干预并非同等幅度、不可直接视为公平贡献份额。'
    reports['09-course-report.md']+='\n\n参考来源（沿用项目既有来源核验）：\n\n- 数据版本与汇编许可：[scPerturb Zenodo v1.4](https://doi.org/10.5281/zenodo.13350497)，CC BY 4.0。\n- 原始研究：[Norman等，Science 2019](https://doi.org/10.1126/science.aax4438)。\n- [GraphSAGE原论文](https://proceedings.neurips.cc/paper/2017/file/5dd9db5e033da9c6fb5ba83c7a7ebea9-Paper.pdf)。\n- [Signed GCN原论文](https://arxiv.org/abs/1808.06354)，本项目未照搬其社会网络平衡理论。'
    for name,content in reports.items():(OUT/name).write_text(content+'\n',encoding='utf-8')
    (OUT/'README.md').write_text('# 阶段7结果索引\n\n'+'\n'.join(f'- [{name}]({name})' for name in reports)+'\n\n复现：独立CPU环境运行python scripts/analyze_stage7.py。只进行冻结验证模型解释及既有结果整理；不会打开测试标签或重新推理测试目标。',encoding='utf-8')

if __name__=='__main__':main()
