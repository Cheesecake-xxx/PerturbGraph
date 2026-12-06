本报告来自固定 Norman v1.4 本地文件及真实处理产物；本阶段未训练模型或构图。

# 对照选择与定义比较

原作者 notebook cell 8 以最常见四组为基础、明确排除 NegCtrl1_NegCtrl0；对照类型为 NegCtrl0/10/11 与 NegCtrl0 的组合。[固定源码](https://github.com/thomasmaxwellnorman/Perturbseq_GI/blob/3b25109aeb9c0c2026bd70abd50304a0ad4e5395/GI_generate_populations.ipynb)。
因此主定义采用这三种非靶向标签，NegCtrl1 仍隔离；不是由模型测试表现选出来的。原作者排除 NegCtrl1 的具体原因未确证，不能将其描述成已证明的 off-target。
原始 7275 个扩展候选经预先固定的 QC 后保留 7271 个；NegCtrl0 候选从 2038 变为 2035 个。

主要对照均值在每个 split×gemgroup 内先按三种 control_type 计算细胞平均，再对类型等权；NegCtrl0 单独均值保留为敏感性方案。此加权和 normalize_total 是本项目的透明建模协议，不宣称完整复现作者的归一化方法。
全部 104 个正式目标都有同 gemgroup 对照。对照按 control_type×gemgroup、固定种子42分配 train/validation/test 用途，各集合互斥；HVG仅使用train用途对照。每个集合内的目标共享该集合参考对照，响应误差仍有相关性，不能把目标/细胞数视为独立实验重复。

QC后每组数量：

| control_type | gemgroup | n_cells |
| --- | --- | --- |
| NegCtrl0_NegCtrl0 | 1 | 264 |
| NegCtrl0_NegCtrl0 | 2 | 249 |
| NegCtrl0_NegCtrl0 | 3 | 252 |
| NegCtrl0_NegCtrl0 | 4 | 250 |
| NegCtrl0_NegCtrl0 | 5 | 214 |
| NegCtrl0_NegCtrl0 | 6 | 273 |
| NegCtrl0_NegCtrl0 | 7 | 267 |
| NegCtrl0_NegCtrl0 | 8 | 266 |
| NegCtrl10_NegCtrl0 | 1 | 375 |
| NegCtrl10_NegCtrl0 | 2 | 366 |
| NegCtrl10_NegCtrl0 | 3 | 351 |
| NegCtrl10_NegCtrl0 | 4 | 333 |
| NegCtrl10_NegCtrl0 | 5 | 317 |
| NegCtrl10_NegCtrl0 | 6 | 395 |
| NegCtrl10_NegCtrl0 | 7 | 370 |
| NegCtrl10_NegCtrl0 | 8 | 378 |
| NegCtrl11_NegCtrl0 | 1 | 347 |
| NegCtrl11_NegCtrl0 | 2 | 301 |
| NegCtrl11_NegCtrl0 | 3 | 254 |
| NegCtrl11_NegCtrl0 | 4 | 283 |
| NegCtrl11_NegCtrl0 | 5 | 281 |
| NegCtrl11_NegCtrl0 | 6 | 304 |
| NegCtrl11_NegCtrl0 | 7 | 287 |
| NegCtrl11_NegCtrl0 | 8 | 294 |

详见 control-split-gemgroup.tsv（含用途）、control-definition-comparison.tsv（每用途/技术组的面板表达差异）。
两种定义造成最终目标响应平均绝对差异 0.006847、最大绝对差异 0.217004，单位均为 log1p 归一化表达差值。
这些数值是定义敏感性，不是模型性能，不用于重新选择面板、划分或权重。
