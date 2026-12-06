本报告来自固定 Norman v1.4 本地文件及真实处理产物；本阶段未训练模型或构图。

# 表达矩阵预处理与尺度

scPerturb处理源码直接读取 counts.mtx.gz，转置并按标签选择细胞；QC源码仅增加统计和唯一化标识，没有对X归一化。
结合原论文的UMI实验、整数值全量扫描、逐细胞计数核对和本地MD5，可以将该X作为原始UMI计数矩阵处理。
证据：../evidence/scperturb-source-excerpts.json、../evidence/stage2-count-scale-source.json、../data-audit/structure.json。

固定QC：good_coverage=True、number_of_cells=1、RNA ncounts≥1000、ngenes≥200、percent_mito≤20。没有按验证/测试响应调整阈值，也未施加最高RNA量阈值以免删除激活表型。20%是本项目可复现的初始质量协议，并非论文原样阈值，后续变化需另立版本和敏感性分析。
注意obs.UMI_count是guide UMI，不能用作RNA总量。

变换逐细胞为 log1p(10000×UMI/全部33694基因的RNA总量)。先以完整文库量归一化，之后截取面板，因此面板的归一化总量通常不等于10000，不能再次按面板归一化。
原始全基因矩阵保留在data/raw；正式 cells-panel.h5ad 的 X为log1p归一化表达，layers/counts为同一细胞和基因顺序的原始面板计数。
矩阵全程保持稀疏，仅条件级均值向量转为小型稠密数组。训练用途对照的完整全基因归一化矩阵另存data/interim/stage2/HVG-training-controls-fullgenes.h5ad。
正式维度 [54243, 2000]；峰值工作集约 1668.5 MiB，实测流程耗时 100.9 秒。
