# 固定训练配置

仅73个训练目标参与梯度；16个验证目标用于固定规则的早停和比较；测试响应归档未打开、未生成测试预测。所有结果为真实运行，不做显著性结论。

配置在首次真实训练前锁定于locked-experiment.json：

```json
{
  "stage": "6A",
  "seeds": [
    17,
    29,
    43,
    71,
    101
  ],
  "graph_modes": [
    "full_signed",
    "no_graph",
    "positive_only"
  ],
  "CPU_threads": 4,
  "model": {
    "input_dim": 19,
    "hidden_dim": 32,
    "condition_dim": 16,
    "decoder_hidden_dim": 32,
    "num_layers": 1,
    "dropout": 0.2
  },
  "training": {
    "optimizer": "AdamW",
    "learning_rate": 0.001,
    "weight_decay": 0.01,
    "loss": "MSE",
    "target_batch_size": 73,
    "max_epochs": 300,
    "patience": 30,
    "minimum_improvement": 0.0,
    "selection_metric": "validation macro MAE"
  },
  "development_response_source": "data/interim/stage3/development-data.npz",
  "graph": "data/processed/norman2019-v1/graphs/graph_pearson.npz",
  "test_response_archive_policy": "never open, including for integrity hashing; file-stat checks only",
  "model_selection_policy": "one fixed configuration per graph mode; retain all five seeds, no best-seed selection",
  "sensitivity_experiments": [],
  "real_test_predictions": false
}
```

完全复用阶段5模型类和架构，使用PyTorch默认种子初始化；不加入训练均值残差、不扩大模型。每轮对73目标全批量计算各2000输出的MSE再目标平均，执行一次AdamW更新，验证eval+inference_mode下计算逐目标MAE宏平均；严格改善才保存，连续30轮无改善停止，最多300轮。恢复历史最小验证MAE的checkpoint。

训练MSE是更新前、Dropout打开时的值；验证MAE是更新后、Dropout关闭时的值，两条曲线量纲不同。只选epoch，不搜索学习率、损失或架构，不挑最好种子。训练响应统计：

```json
{
  "n_targets": 73,
  "n_genes": 2000,
  "minimum": -1.1873021125793457,
  "maximum": 3.1126060485839844,
  "absolute_quantiles": {
    "0.5": 0.010880470275878906,
    "0.9": 0.08552007377147675,
    "0.95": 0.14091238379478455,
    "0.99": 0.3207668960094452,
    "0.999": 0.7448740005493164,
    "1.0": 3.1126060485839844
  },
  "n_abs_gt_0_5": 464,
  "n_abs_gt_1": 53,
  "loss_policy": "Predeclared MSE only; no clipping, response normalization, Huber selection or expanded search"
}
```

极端值保留原样。本轮预先限定只有MSE，没有看到验证结果后追加Huber或裁剪。代码版本为源码SHA256快照，Git尚无提交，未虚构commit；详见artifacts/stage6/code-version.json。

载入某个消融checkpoint时，必须依据元数据选择运行时图视图，不能把No-Graph权重直接与完整图搭配：

```python
from perturbgraph.models.gnn.checkpoint import load_checkpoint
from perturbgraph.training.graph_fit import graph_ablation
model, metadata = load_checkpoint(path, expected_gene_ids=inputs.gene_ids)
view = graph_ablation(model, inputs.graph, metadata['provenance']['graph_mode'])
# node/target_features 必须使用冻结Scaler，按阶段2基因顺序提供。
with torch.inference_mode():
    prediction = model(inputs.node_features, view, target_features)
```

独立验收按此方式重载全部15个模型，保存预测逐元素精确复现；没有选出或隐藏任何最佳种子。
