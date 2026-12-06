所有表达运算仅使用5090个training-use对照、固定2000面板。未读取扰动响应数值、未评估验证/测试预测、未训练模型；旧数据与阶段3结果哈希保持不变。

# 网络稳定性与组间支持

seed=42，在24个gemgroup×control_type层分别无放回抽取80%细胞，重复12次，重新计算层内中心/秩和全部候选图。
正式边需：|r|≥0.1、至少9/12次重新进入同一KNN候选、至少11/12次相关符号与全数据一致。边表保存selection_frequency与sign_agreement。
这些是有限次子采样选择频率，不是bootstrap置信区间，更不是独立生物重复或FDR控制。

最终边跨8个gemgroup的符号支持（每组内部仍调整control_type）：

| method | median_sign_agreement | n_edges_sign_agree_at_least_6_of_8 | n_edges_sign_agree_all_8 |
| --- | --- | --- | --- |
| pearson | 1.000000 | 4466 | 4194 |
| spearman | 1.000000 | 3679 | 3662 |

各gemgroup单独K12 union网络的两两Jaccard：

| index | method | min | median | max |
| --- | --- | --- | --- | --- |
| 0 | pearson | 0.049133 | 0.054049 | 0.060068 |
| 1 | spearman | 0.054153 | 0.056941 | 0.060406 |

组间边集重叠偏低，不能把合并数据中稳定直接等同于跨组稳定。单组仅569–690个细胞，阈值相同下更容易出现采样噪声边；低重叠混合了样本量、噪声和潜在异质性，不能据此单独证明生物学组差。
每组完整结果见per-gemgroup-networks.tsv，最终边的每组相关系数见pearson/spearman-final-edge-gemgroup-support.tsv。

另在层内逐基因独立置换3次，保留每基因边际分布、破坏基因间配对；噪声参照见permutation-null-diagnostic.tsv。3次不足以做逐边显著性或多重检验结论，未输出p值或因果判断。
真实产物验收重新执行两种选定配置的全部12次重采样，最终边集合和符号权重重现；旧阶段产物未改。
