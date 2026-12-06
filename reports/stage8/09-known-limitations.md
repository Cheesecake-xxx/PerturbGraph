# known-limitations

本地科研演示用途，无认证、数据库历史记录或跨进程调度。Ridge/MLP/其他消融仅展示旧性能，realtime_inference=false；Full与Mean-response提供实时推理。五种子平均不是实测集成性能，分歧也不构成校准置信区间。GNN未超过Mean-response；四个全零特征不可区分。旧测试真值继续禁止访问；本阶段授权的是产品推理，不是重新科研评价。Linux安装方式提供但未实测。接口返回原始浮点值，不自动持久化用户预测；本次验收样例保留完整向量。
