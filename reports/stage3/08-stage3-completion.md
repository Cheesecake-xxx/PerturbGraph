# 阶段3完成报告

基于真实Norman 2019阶段2固定产物，CPU运行；以下仅为16个验证目标的结果，未评估15个测试目标。

四种基线已训练/验证，产物与自动化验收通过。Mean-response为本轮验证宏RMSE最低模型；测试集尚未评估。

| model | MAE | RMSE | Pearson | Spearman | n_targets | n_defined_Pearson | n_defined_Spearman |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Zero-effect | 0.036408 | 0.073377 | 未定义 | 未定义 | 16 | 0 | 0 |
| Mean-response | 0.030056 | 0.061581 | 0.553986 | 0.464752 | 16 | 16 | 16 |
| Ridge | 0.030185 | 0.061879 | 0.548923 | 0.462450 | 16 | 16 | 16 |
| MLP | 0.030426 | 0.061620 | 0.552025 | 0.452458 | 16 | 16 | 16 |

- [baseline-methods](01-baseline-methods.md)
- [input-features](02-input-features.md)
- [training-records](03-training-records.md)
- [validation-predictions](04-validation-predictions.md)
- [validation-comparison](05-validation-comparison.md)
- [resource-consumption](06-resource-consumption.md)
- [automated-validation](07-automated-validation.md)

复现：scripts/train_stage3.py → pytest tests/test_baselines.py → scripts/validate_stage3.py → scripts/report_stage3.py。

正式模型：artifacts/stage3；开发数据：data/interim/stage3；固定配置：configs/stage3.json。没有改变阶段2输入。完成后停止等待用户检查，不进入构图或GNN阶段。
