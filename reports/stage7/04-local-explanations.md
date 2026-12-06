# 局部预测解释

本阶段不训练、调参、改变架构或图。测试仅整理阶段6B既有预测/指标，解释只在验证目标运行；结果是模型计算敏感性，不是生物因果贡献。

案例在实验前按Ensembl排序选择验证孤立/非孤立各首例，并指定PTPN13，不按误差或测试表现挑选。

| target_standard | ensembl_id | pearson_degree |
| --- | --- | --- |
| PRDM1 | ENSG00000057657 | 0 |
| MAP7D1 | ENSG00000116871 | 2 |
| PTPN13 | ENSG00000163629 | 0 |

| target_id | target_symbol | feature | mean_abs_effect | seed_SD_of_mean_abs_effect |
| --- | --- | --- | --- | --- |
| ENSG00000116871 | MAP7D1 | control_component_correlation_10 | 0.006848 | 0.003474 |
| ENSG00000116871 | MAP7D1 | control_component_correlation_16 | 0.005222 | 0.002426 |
| ENSG00000116871 | MAP7D1 | control_component_correlation_07 | 0.004765 | 0.002370 |
| ENSG00000116871 | MAP7D1 | control_detection_rate | 0.004518 | 0.002518 |
| ENSG00000116871 | MAP7D1 | control_variance_log_expression | 0.004222 | 0.002962 |
| ENSG00000057657 | PRDM1 | control_component_correlation_10 | 0.004110 | 0.002541 |
| ENSG00000163629 | PTPN13 | control_variance_log_expression | 0.002908 | 0.001761 |
| ENSG00000163629 | PTPN13 | control_component_correlation_05 | 0.002563 | 0.002245 |
| ENSG00000057657 | PRDM1 | control_component_correlation_01 | 0.002480 | 0.001020 |
| ENSG00000057657 | PRDM1 | control_component_correlation_16 | 0.002347 | 0.000487 |
| ENSG00000057657 | PRDM1 | control_component_correlation_15 | 0.002153 | 0.002320 |
| ENSG00000163629 | PTPN13 | control_detection_rate | 0.002032 | 0.000716 |
| ENSG00000057657 | PRDM1 | control_component_correlation_03 | 0.001980 | 0.000929 |
| ENSG00000163629 | PTPN13 | control_component_correlation_07 | 0.001819 | 0.000732 |
| ENSG00000163629 | PTPN13 | control_component_correlation_03 | 0.001481 | 0.000850 |

每案例的完整19维×2000输出差值、五种子保存在local-feature-response-differences.npz；正负差值定义为原预测减参考替换预测，不是SHAP或Integrated Gradients，不满足完备性。表中只展示每例影响幅度最高5项，完整表不删减。
