本报告来自固定 Norman v1.4 本地文件及真实处理产物；本阶段未训练模型或构图。

# 自动化数据质量检查

真实产物验证状态：passed。
检查范围：dimensions, gene_order, finite_nonnegative_expression, integer_counts, full_library_normalization, raw_label_preservation, gene_group_split, control_role_partition, equal_guide_aggregation, response_arithmetic。
单元测试覆盖完整文库归一化分母、零文库拒绝、固定种子目标划分、guide等权聚合及既有标签/稀疏扫描测试。
QC-decisions-summary.tsv记录每类别QC失败的首个原因；全部多项指标与原始字段保存在过程旁表。现有单细胞标记不能保证已经排除所有未知双细胞或off-target。
原始MD5再次核验为c870e6967d91c017d9da827bab183cd6；未改动原始文件。没有将全细胞×全基因表达矩阵稠密化。
剩余科学限制：8个gemgroup主要是技术分组而非8个生物重复；多数目标缺少独立sgRNA重复；RHOXF2歧义未解决；固定QC可能影响某些激活表型；共享同用途对照仍令不同目标的响应误差相关。
这些限制没有被样本数放大或模型指标掩盖，本阶段没有模型指标。
