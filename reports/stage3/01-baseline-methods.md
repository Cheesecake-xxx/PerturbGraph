基于真实Norman 2019阶段2固定产物，CPU运行；以下仅为16个验证目标的结果，未评估15个测试目标。

# 基础模型技术说明

任务：输入目标基因的对照特征，输出固定2000基因的条件平均CRISPRa响应。
表达尺度沿用阶段2：先对细胞UMI按完整33694基因文库归一化到10000并log1p，再计算同gemgroup对照差值，先平均gemgroup、后等权平均guide。
输出不是原始UMI变化或log2 fold-change，也不是一对一细胞反事实。

- Zero-effect：恒为2000维零向量，0个估计参数。
- Mean-response：仅对73个训练目标等权取平均响应，保存2000个统计值；不按细胞数加权。
- Ridge：19维标准化对照特征→2000维多输出岭回归，带截距，SVD解算；验证选择alpha。
- MLP：19→Linear(32或64)→ReLU→Dropout(0.2)→Linear(2000)，PyTorch原生CPU自主实现。输出偏置初始化为训练平均响应，末层权重为小随机数；没有使用验证均值初始化。
  AdamW，lr=0.001，weight_decay=0.01，73目标全批训练，最多500轮、patience=30，恢复验证宏RMSE最低的checkpoint。

统一使用predict(X)二维输入/输出契约；训练入口scripts/train_stage3.py，指标模块evaluation/metrics.py，CPU训练与早停模块training/fit.py。
保存后的推理入口scripts/predict_baseline.py，只需要固定面板内基因ID以查找对照特征；ID并未作为数值特征。

参考实现语义：[sklearn Ridge](https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.Ridge.html)、[PyTorch复现说明](https://docs.pytorch.org/docs/2.15/notes/randomness.html)。
