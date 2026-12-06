# 冻结制品推理契约

模型路径、配置、Scaler、特征、图与源码的精确SHA256见artifact-inventory.json和阶段6B freeze.json；训练源码完整归档在artifacts/stage6/source-snapshot.zip。本阶段不复制或覆盖权重。

输入顺序必须按固定gene-panel.tsv的Ensembl ID核对，不能按名称重新排序。节点特征为[2000,19]，目标特征为[B,19]，两者定义和冻结Scaler相同。输出[B,2000]，是条件平均log1p标准化表达差，不是原始计数或log2倍数变化。

图模型复用以下已有接口，不在本阶段增加训练或服务入口：

```python
import torch
from perturbgraph.training.gnn_inputs import load_graphsage_inputs
from perturbgraph.models.gnn.checkpoint import load_checkpoint
from perturbgraph.training.graph_fit import graph_ablation

inputs = load_graphsage_inputs(project_root)
model, metadata = load_checkpoint(checkpoint_path, expected_gene_ids=inputs.gene_ids)
# 应先逐项校验metadata['provenance']['input_sha256']与本地输入文件。
graph = graph_ablation(model, inputs.graph, metadata['provenance']['graph_mode'])
# 科研复核仅使用原训练/验证目标，不对已退休测试目标重新推理。
assert target_id in set(inputs.targets.loc[inputs.targets.split.ne('test'), 'ensembl_id'])
with torch.inference_mode():
    delta = model(inputs.node_features, graph, inputs.target_features(target_id))
```

基线使用原joblib或MLP checkpoint，按阶段3训练Scaler的float64路径transform，再调用predict；不要为比较重拟合Scaler。原baseline CLI仍保留测试封存限制。

必须区分计算可运行与预测有效：这些GNN权重尚无超越Mean-response的证据。软件后续如展示可靠性，应显示模型版本、适用细胞系/干预类型和未校准分歧，不把种子SD当作概率置信区间。
