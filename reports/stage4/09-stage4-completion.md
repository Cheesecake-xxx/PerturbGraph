# 阶段4完成报告

所有表达运算仅使用5090个training-use对照、固定2000面板。未读取扰动响应数值、未评估验证/测试预测、未训练模型；旧数据与阶段3结果哈希保持不变。

| method | n_edges | mean_degree | n_isolated | n_positive | n_negative | largest_component |
| --- | --- | --- | --- | --- | --- | --- |
| pearson | 4596 | 4.596000 | 1185 | 3917 | 679 | 772 |
| spearman | 3683 | 3.683000 | 1437 | 3166 | 517 | 563 |

主图：pearson-k12-union；自动单元测试3项通过，真实图重算与完整选定配置重采样复现通过。

- [control-expression](01-control-expression.md)
- [gemgroup-effects](02-gemgroup-effects.md)
- [pearson-graph](03-pearson-graph.md)
- [spearman-graph](04-spearman-graph.md)
- [topk-comparison](05-topk-comparison.md)
- [stability](06-stability.md)
- [isolated-nodes](07-isolated-nodes.md)
- [main-graph-selection](08-main-graph-selection.md)

正式数据：data/processed/norman2019-v1/graphs；配置：configs/stage4.json。复现：scripts/build_stage4.py → pytest tests/test_graphs.py → scripts/validate_stage4.py → scripts/report_stage4.py。

已停止等待用户检查，不开始GraphSAGE或其他GNN开发。
