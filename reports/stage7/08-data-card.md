# 数据卡

NormanWeissman2019_filtered.h5ad，scPerturb v1.4，Zenodo13350497；原始111445×33694，K562 CRISPRa。来源、原论文及许可原证据沿用data/manifests/norman2019.json、docs/norman2019-verification.md和reports/data-audit，未重新推断许可。

阶段2QC后正式54243×2000；104目标固定73/16/15。主要对照为原作者设计支持的NegCtrl0/10/11组合，排除NegCtrl1；no_reads_found不能当可靠阴性对照。5090训练用途对照用于HVG/SVD/构图。全基因文库归一到10000再log1p，不对面板二次归一。目标×guide×gemgroup先减匹配对照，gemgroup后guide等权汇总。guide不是独立生物重复。

历史名保留稳定Ensembl映射；RHOXF2/RHOXF2B歧义目标排除。2000面板含104强制靶点及训练对照HVG，4个强制目标对照零表达。批次×对照类型中心化，Pearson|r|≥0.1、K12 union与12次分层稳定性筛选后4596无向边（3917正/679负），1185孤立。不是因果网络。详见阶段2/4方法和数据审计原文。
