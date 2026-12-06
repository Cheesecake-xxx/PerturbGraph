# 阶段4.5：图网络适用性专项审计

结论：正式主图可作保守的带符号关联先验，不能直接承担仅靠局部扰动标记传播的普通GraphSAGE方案。104个扰动目标中仅30个有邻居；应保留self路径、正负通道与全局目标条件，并明确74个孤立目标的适用性限制。

- [扰动目标覆盖率及全部孤立目标名称](01-target-coverage.md)
- [59.25%孤立节点的互斥来源](02-isolation-sources.md)
- [度数、组件、符号及跨组支持](03-graph-structure.md)
- [24种既有候选图比较](04-alternative-graphs.md)
- [GraphSAGE设计建议与小样本预算](05-graphsage-design.md)
- [阶段完成报告](06-stage4_5-completion.md)
- [实际自动化验收记录](verification.md)

关键机器可读表：

- `target-node-audit.tsv`：全部104目标，固定split、正负邻居、孤立原因、组件与1/2跳覆盖。
- `isolated-targets.tsv`：74个孤立目标，保留原始与标准化名称及Ensembl ID。
- `node-structure-audit.tsv`：全部2000节点，稳定性筛选前后度数与逐节点证据。
- `candidate-comparison.tsv`：24个候选阶段，密度、组件、边稳定性、目标覆盖。
- `candidate-target-degrees.tsv`：24×104条逐图逐目标度数记录。
- `candidate-coverage-vs-main.tsv`：相对主图新增/失去覆盖的目标名称。
- `degree-quantiles.tsv`、`degree-histogram.tsv`、`component-sizes.tsv`：完整分布。
- `isolation-sources.tsv`、`target-isolation-sources.tsv`、`detection-isolation-summary.tsv`：来源及表达支持。
- `main-edge-cross-group-warnings.tsv`：合并样本稳定、但少于4个gemgroup同号的50条正式边；未筛除。
- `positive-only-view.json`：仅正边运行时视图的结构影响；未写出或修改网络文件。
- `data-access-audit.json`、`legacy-sha256-before.json`、`legacy-sha256-after.json`：来源边界与128个旧文件完整性。

复现（在项目根目录运行）：

```powershell
& 'D:\anacondause\envs\perturbgraph-cpu\python.exe' scripts/audit_stage4_5.py
& 'D:\anacondause\envs\perturbgraph-cpu\python.exe' -m pytest tests/test_stage4_5_audit.py -q --junitxml=reports/stage4_5/tests.xml
```

审计脚本只写本目录，不调用构图或训练脚本。完整性检查会读取响应归档的原始字节计算哈希，但从不解码响应数组；不进行验证/测试响应分析。运行耗时随磁盘缓存变化，见`validation.json`，并非GNN资源测试。

阶段已停止在审计范围内；下一阶段须等待用户检查。
