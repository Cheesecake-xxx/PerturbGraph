# 训练数据接口审计

仅73个训练目标参与梯度；16个验证目标用于固定规则的早停和比较；测试响应归档未打开、未生成测试预测。所有结果为真实运行，不做显著性结论。

实读维度：{"nodes": [2000, 19], "train_features": [73, 19], "validation_features": [16, 19], "train_response": [73, 2000], "validation_response": [16, 2000]}。正式源标签为data/processed/norman2019-v1/target-responses.npz；本阶段只读取阶段3已验收的89目标development-data.npz缓存，不打开混合测试响应归档，不重新计算标签。新增train/validation分离副本位于data/interim/stage6。

节点与目标均使用同一19维列序：

1. control_mean_log_expression
2. control_variance_log_expression
3. control_detection_rate
4. control_component_correlation_01
5. control_component_correlation_02
6. control_component_correlation_03
7. control_component_correlation_04
8. control_component_correlation_05
9. control_component_correlation_06
10. control_component_correlation_07
11. control_component_correlation_08
12. control_component_correlation_09
13. control_component_correlation_10
14. control_component_correlation_11
15. control_component_correlation_12
16. control_component_correlation_13
17. control_component_correlation_14
18. control_component_correlation_15
19. control_component_correlation_16

前三列为训练用途对照的均值、总体方差、检出率；后16列是基因表达与对照SVD细胞分数的中心化Pearson相关。不是目标ID独热。SVD仅由5090个训练用途对照拟合，Scaler仅由73个训练目标拟合，本阶段只应用冻结变换。

基因ID严格对齐阶段2固定2000面板、图节点和响应列；目标严格按原始73/16/15清单。缓存训练均值与原Mean-response权重一致；四种旧基线验证真值与本阶段逐行完全相同。完整IDs、特征序和SHA256见data-interface-audit.json和artifacts/stage6/feature-order.json。

输出仍是匹配对照后的条件平均log1p标准化表达差，gemgroup后guide等权，不是单细胞配对，也不是log2 fold change。含测试信息的4个混合表达/响应归档只核对stat(size,mtime)，连哈希读取也不执行；其余旧文件SHA256核对，详见legacy-before/after.json。
