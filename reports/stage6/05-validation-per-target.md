# 验证集逐目标结果

仅73个训练目标参与梯度；16个验证目标用于固定规则的早停和比较；测试响应归档未打开、未生成测试预测。所有结果为真实运行，不做显著性结论。

240条神经模型逐目标记录见validation-per-target.tsv（15次×16目标），64条旧基线记录见baseline-per-target.tsv；16×2000预测与真实向量保存在各run/validation.npz，不隐藏单目标。

逐目标跨种子均值和标准差见per-target-seed-summary.tsv。相关系数使用原阶段3 evaluation.metrics.evaluate；常量向量标记未定义，不以0替代；有效相关数见seed-macro-metrics.tsv。

各运行对Mean-response的胜负（MAE越小越好）：

| model | seed | MAE_win | MAE_loss | MAE_tie | MAE_undefined |
| --- | --- | --- | --- | --- | --- |
| Signed GraphSAGE | 17 | 1 | 15 | 0 | 0 |
| Signed GraphSAGE | 29 | 1 | 15 | 0 | 0 |
| Signed GraphSAGE | 43 | 4 | 12 | 0 | 0 |
| Signed GraphSAGE | 71 | 3 | 13 | 0 | 0 |
| Signed GraphSAGE | 101 | 4 | 12 | 0 | 0 |
| No-Graph | 17 | 3 | 13 | 0 | 0 |
| No-Graph | 29 | 1 | 15 | 0 | 0 |
| No-Graph | 43 | 5 | 11 | 0 | 0 |
| No-Graph | 71 | 2 | 14 | 0 | 0 |
| No-Graph | 101 | 4 | 12 | 0 | 0 |
| Positive-only | 17 | 1 | 15 | 0 | 0 |
| Positive-only | 29 | 2 | 14 | 0 | 0 |
| Positive-only | 43 | 5 | 11 | 0 | 0 |
| Positive-only | 71 | 2 | 14 | 0 | 0 |
| Positive-only | 101 | 4 | 12 | 0 | 0 |

完整各目标、四指标差值与胜负见target-wins-vs-mean-response.tsv，正MAE差表示更差；相关性则越大越好。没有计算统计显著性。
