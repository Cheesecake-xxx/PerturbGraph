# 特征贡献分析

本阶段不训练、调参、改变架构或图。测试仅整理阶段6B既有预测/指标，解释只在验证目标运行；结果是模型计算敏感性，不是生物因果贡献。

| path | feature | mean | std |
| --- | --- | --- | --- |
| node_context | control_component_correlation_01 | 0.004318 | 0.001759 |
| node_context | control_component_correlation_02 | 0.004690 | 0.001033 |
| node_context | control_component_correlation_03 | 0.002888 | 0.000466 |
| node_context | control_component_correlation_04 | 0.003657 | 0.000116 |
| node_context | control_component_correlation_05 | 0.005293 | 0.000836 |
| node_context | control_component_correlation_06 | 0.006562 | 0.000854 |
| node_context | control_component_correlation_07 | 0.001988 | 0.000172 |
| node_context | control_component_correlation_08 | 0.002125 | 0.000245 |
| node_context | control_component_correlation_09 | 0.001713 | 0.000319 |
| node_context | control_component_correlation_10 | 0.001994 | 0.000248 |
| node_context | control_component_correlation_11 | 0.001750 | 0.000142 |
| node_context | control_component_correlation_12 | 0.001665 | 0.000195 |
| node_context | control_component_correlation_13 | 0.002117 | 0.000230 |
| node_context | control_component_correlation_14 | 0.003240 | 0.000309 |
| node_context | control_component_correlation_15 | 0.001425 | 0.000266 |
| node_context | control_component_correlation_16 | 0.001465 | 0.000323 |
| node_context | control_detection_rate | 0.003119 | 0.000442 |
| node_context | control_mean_log_expression | 0.002675 | 0.000403 |
| node_context | control_variance_log_expression | 0.003244 | 0.000192 |
| target_condition | control_component_correlation_01 | 0.001460 | 0.000391 |
| target_condition | control_component_correlation_02 | 0.001698 | 0.000902 |
| target_condition | control_component_correlation_03 | 0.002078 | 0.000751 |
| target_condition | control_component_correlation_04 | 0.002360 | 0.000844 |
| target_condition | control_component_correlation_05 | 0.002901 | 0.001532 |
| target_condition | control_component_correlation_06 | 0.001989 | 0.000552 |
| target_condition | control_component_correlation_07 | 0.002369 | 0.000424 |
| target_condition | control_component_correlation_08 | 0.002343 | 0.000740 |
| target_condition | control_component_correlation_09 | 0.001375 | 0.000395 |
| target_condition | control_component_correlation_10 | 0.002637 | 0.000789 |
| target_condition | control_component_correlation_11 | 0.001491 | 0.000775 |
| target_condition | control_component_correlation_12 | 0.002315 | 0.000690 |
| target_condition | control_component_correlation_13 | 0.002348 | 0.001278 |
| target_condition | control_component_correlation_14 | 0.000930 | 0.000222 |
| target_condition | control_component_correlation_15 | 0.001956 | 0.000897 |
| target_condition | control_component_correlation_16 | 0.002224 | 0.000873 |
| target_condition | control_detection_rate | 0.002524 | 0.000774 |
| target_condition | control_mean_log_expression | 0.001713 | 0.000371 |
| target_condition | control_variance_log_expression | 0.002477 | 0.000585 |

19维为对照均值、方差、检出率和16个对照SVD相关。分别在目标条件输入和全部节点的一列替换标准化值0（冻结训练目标均值），其余输入固定。统计2000输出平均绝对变化，五个种子全部报告。这是单变量参考替换敏感性，不是可加性归因；特征相关、参考可能离开数据流形，不能比较为生物作用强弱。两个路径分别变化，避免混淆目标条件与静态节点上下文。
