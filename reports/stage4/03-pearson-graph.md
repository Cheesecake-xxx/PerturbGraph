所有表达运算仅使用5090个training-use对照、固定2000面板。未读取扰动响应数值、未评估验证/测试预测、未训练模型；旧数据与阶段3结果哈希保持不变。

# Pearson带符号关联图

正式选中配置：pearson-k12-union，并施加固定相关强度、检出支持和分层稳定性阈值。

| n_nodes | n_edges | mean_degree | min_degree | max_degree | n_isolated | n_isolated_eligible | n_components | largest_component | n_positive | n_negative | density | correlation_min | correlation_max | abs_weight_median | abs_weight_p05 | abs_weight_p95 | method | k | strategy | stage | median_selection_frequency | stable_edge_fraction |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2000 | 4596 | 4.596000 | 0 | 144 | 1185 | 1173 | 1202 | 772 | 3917 | 679 | 0.002299 | -0.383405 | 0.717937 | 0.172629 | 0.108464 | 0.367850 | pearson | 12 | union | stable | 1.000000 | 0.798888 |

pearson_edges.tsv每行一个无向边，source_index<target_index；graph_pearson.npz为2000×2000对称CSR，两个方向均保存原始有符号相关系数。
absolute_weight=abs(correlation)只作为额外幅度字段，sign与edge_type保留方向符号，未把负边变为正边。
NaN相关不用于补边：零方差列标为无效，内部零值是缺边哨兵，并非把未定义相关宣称为统计上的零相关。
