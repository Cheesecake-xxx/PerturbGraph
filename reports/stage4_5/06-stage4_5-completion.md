# 阶段4.5完成报告

本审计仅解析既有节点、目标划分、候选边、图矩阵和对照特征；未解码扰动响应归档。验证/测试目标仅用于身份和拓扑统计。未构图、补边、训练或修改旧产物。

| split | targets | nonisolated | isolated | isolated_percent |
| --- | --- | --- | --- | --- |
| train | 73 | 21 | 52 | 71.2329 |
| validation | 16 | 4 | 12 | 75.0000 |
| test | 15 | 5 | 10 | 66.6667 |

**结论：当前主图适合作为保守带符号先验开展受控实验，不适合直接使用仅靠局部扰动标记传播的普通GraphSAGE。必须调整消息传递设计。** 推荐32维、1层正负双通道，加自分支与全局目标条件；最多2层作为后续验证比较，参数解析预算5857–8961，未实现或训练。

59.25%孤立来源：表达支持不足12、相关幅度未达阈值1077、稳定筛选失去全部邻居96。104目标中74孤立；四个指定零表达目标信息不足，不能靠GNN恢复。现存K8/K16稳定union不能改善覆盖，暂不替换正式主图。

验收重新统计全部24个现存图变体，核对双图CSR/边表/节点顺序与孤立归因；旧产物 128 个文件SHA256前后相同。未打开响应数组。审计脚本可复现，详细结果见validation.json、data-access-audit.json及两个哈希快照。

报告索引：

- [01-target-coverage.md](01-target-coverage.md)
- [02-isolation-sources.md](02-isolation-sources.md)
- [03-graph-structure.md](03-graph-structure.md)
- [04-alternative-graphs.md](04-alternative-graphs.md)
- [05-graphsage-design.md](05-graphsage-design.md)

停止在阶段4.5，等待用户检查；没有进入GNN开发。
