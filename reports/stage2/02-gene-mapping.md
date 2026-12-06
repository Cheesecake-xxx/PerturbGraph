本报告来自固定 Norman v1.4 本地文件及真实处理产物；本阶段未训练模型或构图。

# 基因标识与靶向映射

保留原始扰动标签、原始符号、标准符号与原始稳定Ensembl ID；没有按名字相似度合并。
原作者映射与官方 Ensembl 稳定 ID 查询交叉核验：

- C19orf26 → CBARP，ENSG00000099625。
- C3orf72 → FOXL2NB，ENSG00000206262。
- KIAA1804 → 原矩阵 RP5-862P8.2 → 当前 MAP3K21，ENSG00000143674。

官方原始响应保存在 ../evidence/stage2-ensembl-mapping.json；原作者依据保存在 ../evidence/norman-author-processing.json。
NCBI官方别名交叉来源：[CBARP](https://www.ncbi.nlm.nih.gov/gene/255057)、[FOXL2NB](https://www.ncbi.nlm.nih.gov/gene/401089)、[MAP3K21](https://www.ncbi.nlm.nih.gov/gene/84451)。
RHOXF2与RHOXF2B有不同的Ensembl ID，作者指出guide可能主要作用于后者。保留歧义，不自动改名，排除对应单基因扰动目标；两个表达基因节点不强行合并。
其余符号沿用数据版本中的注释，未声称已对全转录组执行当前HGNC更新。
完整105目标映射及排除理由见 target-mapping.tsv，正式目标 104 个。
