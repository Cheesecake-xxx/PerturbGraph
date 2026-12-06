本报告来自固定 Norman v1.4 本地文件及真实处理产物；本阶段未训练模型或构图。

# 条件平均扰动响应

每target×guide_id×gemgroup先计算log1p归一化表达的细胞平均，再减去同split×gemgroup的三类等权对照平均。
对每个guide先等权平均有效gemgroup的差值，再对guide_id等权平均得到目标响应；细胞多的guide不会自动获得更高权重。保留NegCtrl0单定义的相同层次计算。
每个扰动小组和每个对照类型至少5个细胞，否则标记为未匹配；本次 3 个扰动小组因细胞数不足未进入响应。

| target | guide_id | gemgroup | split | n_cells | reason |
| --- | --- | --- | --- | --- | --- |
| ENSG00000123364 | HOXC13_NegCtrl0;HOXC13_NegCtrl0_1 | 5 | train | 4 | insufficient matched perturbation/control group |
| ENSG00000123364 | HOXC13_NegCtrl0;HOXC13_NegCtrl0_1 | 7 | train | 4 | insufficient matched perturbation/control group |
| ENSG00000123364 | HOXC13_NegCtrl0;HOXC13_NegCtrl0_2 | 5 | train | 3 | insufficient matched perturbation/control group |

有效小组 1221 个、目标 104 个。group元数据保存原始guide_id、gemgroup、细胞数和对照数量。
group-responses数组同时保存mean_log_expression、control_mean_log_expression、delta、delta_NegCtrl0。
target-responses.npz保存delta、delta_NegCtrl0、control_state、gene_ids、target_ids、splits；response-targets.tsv给出行顺序。完整原始标签位于cells-panel.obs及过程旁表。
guide_id是构建体标签，不保证是独立sgRNA或独立生物重复。此输出是均值log表达的差，不是log2 fold-change，也不是同一细胞配对反事实；没有随机一对一配对。
小组过少的细胞仍在QC后细胞矩阵中，是否参与条件响应以guide-gemgroup-metadata.tsv为准，不能将全部细胞直接视为等权条件训练样本。
