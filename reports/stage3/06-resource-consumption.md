基于真实Norman 2019阶段2固定产物，CPU运行；以下仅为16个验证目标的结果，未评估15个测试目标。

# 模型资源消耗

| model | parameter_count | elapsed_seconds | baseline_RSS_MiB | sampled_peak_RSS_MiB | sampled_increment_RSS_MiB | prediction_seconds_16_targets |
| --- | --- | --- | --- | --- | --- | --- |
| Zero-effect | 0 | 0.000828 | 434.070312 | 434.132812 | 0.062500 | 0.000054 |
| Mean-response | 2000 | 0.000576 | 434.261719 | 434.285156 | 0.023438 | 0.000153 |
| Ridge | 40000 | 0.004169 | 440.625000 | 440.843750 | 0.218750 | 0.000637 |
| MLP | 66640 | 0.237289 | 440.828125 | 450.742188 | 9.914062 | 0.000299 |

参数口径：Mean-response的2000项为训练均值统计值；Ridge为系数和截距；MLP为可训练参数。Zero-effect为0。
elapsed_seconds是选定候选的fit/早停耗时，不含解释器启动、输入哈希、特征构建、指标计算及全部搜索。
完整搜索耗时可从training-trials.json求和；同种子复现检查是额外训练，不计入每候选fit时间。
内存为每次fit期间每10ms采样的进程绝对RSS及相对该次开始的增量，包含Python/PyTorch公共运行时，短操作可能漏采瞬时峰值；不是模型权重独占内存。
对照特征构建实测耗时1.592秒，采样峰值RSS 538.45 MiB。
本次环境Python 3.12.16、torch 2.15.0+cpu、numpy 2.5.5，纯CPU。没有CUDA算子或外部训练API。
