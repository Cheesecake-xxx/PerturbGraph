所有表达运算仅使用5090个training-use对照、固定2000面板。未读取扰动响应数值、未评估验证/测试预测、未训练模型；旧数据与阶段3结果哈希保持不变。

# Spearman分层秩关联图

正式选中配置：spearman-k12-union。并列值使用average秩，零值的大量并列不随机打破。

| n_nodes | n_edges | mean_degree | min_degree | max_degree | n_isolated | n_isolated_eligible | n_components | largest_component | n_positive | n_negative | density | correlation_min | correlation_max | abs_weight_median | abs_weight_p05 | abs_weight_p95 | method | k | strategy | stage | median_selection_frequency | stable_edge_fraction |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2000 | 3683 | 3.683000 | 0 | 152 | 1437 | 1425 | 1438 | 563 | 3166 | 517 | 0.001842 | -0.376437 | 0.626726 | 0.184309 | 0.108480 | 0.385209 | spearman | 12 | union | stable | 1.000000 | 0.843757 |

spearman_edges.tsv和graph_spearman.npz保留完整符号和相同节点顺序。
分层秩变换降低表达幅度极端值的影响，但检出率低、大量并列值仍限制分辨率；未将其称为天然更可靠或因果证据。
