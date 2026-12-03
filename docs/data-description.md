# 数据与许可

Norman et al. Science 2019，K562 CRISPRa；scPerturb v1.4固定Zenodo13350497，汇编许可CC BY 4.0，需保留原作者及scPerturb引用。原文件NormanWeissman2019_filtered.h5ad，698680199字节，MD5 c870e6967d91c017d9da827bab183cd6。实读111445×33694；正式QC后54243×2000，104单目标（73/16/15）。

完整文库UMI归一到10000后log1p再截面板，不二次归一。每target/guide/gemgroup减同组可靠对照，先gemgroup后guide等权；细胞数不等于独立生物重复。主对照基于NegCtrl0/10/11，no_reads_found不是可靠阴性对照。历史基因名按Ensembl映射，RHOXF2歧义目标排除。

图仅用训练用途对照，gemgroup×control_type中心化，Pearson K12 union、|r|≥0.1和分层重采样筛选：4596边（3917正、679负），1185孤立节点。是关联图而非因果调控网。

来源：[固定数据版本](https://doi.org/10.5281/zenodo.13350497)、[原始论文](https://doi.org/10.1126/science.aax4438)。原审计见reports/data-audit与stage2；本阶段不再打开原始数据或测试响应。
