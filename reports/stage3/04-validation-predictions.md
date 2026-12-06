基于真实Norman 2019阶段2固定产物，CPU运行；以下仅为16个验证目标的结果，未评估15个测试目标。

# 验证集预测向量与真实响应

validation/zero-effect.npz、mean-response.npz、ridge.npz、mlp.npz分别保存truth、prediction、target_ids、gene_ids。
每个truth/prediction均为16×2000；行是固定验证目标，列是阶段2固定基因顺序。逐目标四指标位于validation-per-target.tsv。
真实验收重新计算指标并与汇总逐项一致；重新载入四种模型，对未用于参数拟合的验证目标进行2000维推理，预测与保存向量一致。
没有输出测试集真实向量、预测或排名；基线CLI也会拒绝本阶段封存的测试目标。
推理示例（用验证清单中的目标ID替换）：

```powershell
conda activate perturbgraph-cpu
python scripts/predict_baseline.py --model Ridge --target-id <验证目标Ensembl_ID> --output reports/stage3/example-prediction.npz
```
