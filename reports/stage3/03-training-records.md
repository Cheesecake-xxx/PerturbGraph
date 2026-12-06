基于真实Norman 2019阶段2固定产物，CPU运行；以下仅为16个验证目标的结果，未评估15个测试目标。

# 模型训练与选择记录

固定目标划分73训练/16验证/15测试封存，seed=42，PyTorch CPU线程4，启用确定性算法。训练数据和划分SHA256在data-access-audit.json。
只在预定小网格内试验，不在看到结果后扩大搜索：Ridge alpha=[0.1, 1, 10, 100, 1000]；MLP hidden=[32, 64]，其余设置固定。
选参准则：逐验证目标计算RMSE，再对16个目标宏平均。所有候选记录：

| model | configuration | validation_macro_RMSE | best_epoch | epochs_run | fit_seconds |
| --- | --- | --- | --- | --- | --- |
| Zero-effect | {} | 0.073377 | — | — | 0.000828 |
| Mean-response | {} | 0.061581 | — | — | 0.000576 |
| Ridge | {'alpha': 0.1} | 0.077490 | — | — | 0.008583 |
| Ridge | {'alpha': 1} | 0.077195 | — | — | 0.004171 |
| Ridge | {'alpha': 10} | 0.071584 | — | — | 0.005099 |
| Ridge | {'alpha': 100} | 0.064095 | — | — | 0.004232 |
| Ridge | {'alpha': 1000} | 0.061879 | — | — | 0.004169 |
| MLP | {'hidden': 32, 'weight_decay': 0.01, 'dropout': 0.2} | 0.061620 | 1 | 31 | 0.237289 |
| MLP | {'hidden': 64, 'weight_decay': 0.01, 'dropout': 0.2} | 0.061829 | 2 | 32 | 0.090956 |

选定Ridge alpha=1000；MLP hidden=32，best_epoch=1，实际运行31轮。
MLP逐轮训练MSE及验证宏RMSE见MLP-hidden-32-history.tsv和MLP-hidden-64-history.tsv。
候选选择后重复训练选定Ridge和MLP，验证预测最大差异均为0，详见reproducibility.json。重复训练仅验证复现性，没有改变候选范围或重新选择。
完整记录training-trials.json含每次资源实测；权重和缩放器保存于artifacts/stage3。
