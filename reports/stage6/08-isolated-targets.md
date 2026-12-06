# 孤立目标与全零特征限制

仅73个训练目标参与梯度；16个验证目标用于固定规则的早停和比较；测试响应归档未打开、未生成测试预测。所有结果为真实运行，不做显著性结论。

分层一律依据正式主图目标度数：验证孤立12目标、非孤立4目标；不能按不同消融重新定义群组。分层不是改变主评价16目标的宏平均。

| model | isolation_group | n_targets | MAE_mean | MAE_std | RMSE_mean | Pearson_mean | Spearman_mean |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Signed GraphSAGE | isolated | 12 | 0.032738 | 0.000393 | 0.065173 | 0.592069 | 0.442021 |
| Signed GraphSAGE | nonisolated | 4 | 0.031837 | 0.002417 | 0.059383 | 0.311088 | 0.290346 |
| No-Graph | isolated | 12 | 0.032382 | 0.000255 | 0.064781 | 0.595000 | 0.456584 |
| No-Graph | nonisolated | 4 | 0.033441 | 0.005928 | 0.060168 | 0.316707 | 0.294954 |
| Positive-only | isolated | 12 | 0.032653 | 0.000274 | 0.065170 | 0.591109 | 0.445626 |
| Positive-only | nonisolated | 4 | 0.033313 | 0.003887 | 0.060068 | 0.310091 | 0.287979 |
| MLP | isolated | 12 | 0.030823 | 未定义/不适用 | 0.062388 | 0.619815 | 0.495104 |
| MLP | nonisolated | 4 | 0.029232 | 未定义/不适用 | 0.059315 | 0.348655 | 0.324521 |
| Mean-response | isolated | 12 | 0.030588 | 未定义/不适用 | 0.062320 | 0.621309 | 0.506114 |
| Mean-response | nonisolated | 4 | 0.028459 | 未定义/不适用 | 0.059365 | 0.352017 | 0.340666 |
| Ridge | isolated | 12 | 0.030657 | 未定义/不适用 | 0.062496 | 0.617594 | 0.504285 |
| Ridge | nonisolated | 4 | 0.028771 | 未定义/不适用 | 0.060025 | 0.342908 | 0.336947 |
| Zero-effect | isolated | 12 | 0.038549 | 未定义/不适用 | 0.077969 | 未定义/不适用 | 未定义/不适用 |
| Zero-effect | nonisolated | 4 | 0.029985 | 未定义/不适用 | 0.059602 | 未定义/不适用 | 未定义/不适用 |

逐运行分层结果见isolation-per-run.tsv，各目标见validation-per-target.tsv。组别仅4/12，受目标构成影响，不作显著性或因果结论。

FOXF1、HOXA13、MAP2K6在训练集，PTPN13在验证集。这四个目标原始19维描述全零，冻结Scaler后仍完全相同，又是孤立节点。独立验收对全部15个训练模型确认：四个条件的完整预测向量相同，四个对应输出节点也在同条件下同值（max difference=0），见zero-feature-checks.tsv。Dropout随机差异不是可识别生物信息。

三个训练目标真实响应并不相同：

| target_a | target_b | true_response_MAE_between_targets | note |
| --- | --- | --- | --- |
| FOXF1 | HOXA13 | 0.060714 | Different observed training labels despite indistinguishable input conditions |
| FOXF1 | MAP2K6 | 0.030345 | Different observed training labels despite indistinguishable input conditions |
| HOXA13 | MAP2K6 | 0.080978 | Different observed training labels despite indistinguishable input conditions |

这说明相同输入面对不同标签的不可识别性仍存在，模型无法同时恢复其特异响应。PTPN13的所有模型验证指标保存在PTPN13-validation-metrics.tsv；未为解决此问题加入ID embedding、随机标识或虚假边。
