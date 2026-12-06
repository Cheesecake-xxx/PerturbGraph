# 扰动目标图覆盖率

本审计仅解析既有节点、目标划分、候选边、图矩阵和对照特征；未解码扰动响应归档。验证/测试目标仅用于身份和拓扑统计。未构图、补边、训练或修改旧产物。

| split | targets | nonisolated | isolated | coverage_percent | isolated_percent | mean_degree | q25_degree | median_degree | q75_degree | q90_degree | max_degree |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| train | 73 | 21 | 52 | 28.7671 | 71.2329 | 3.3425 | 0.0000 | 0.0000 | 1.0000 | 7.0000 | 69 |
| validation | 16 | 4 | 12 | 25.0000 | 75.0000 | 4.5625 | 0.0000 | 0.0000 | 0.5000 | 7.0000 | 57 |
| test | 15 | 5 | 10 | 33.3333 | 66.6667 | 3.3333 | 0.0000 | 0.0000 | 1.0000 | 3.2000 | 42 |

非孤立共 30/104；孤立 74/104。非孤立只表示至少有一个邻居，不保证具有可预测的扰动机制或两跳全局覆盖。

train 孤立目标：ARRDC3、BAK1、BCL2L11、BCORL1、BPGM、FOXL2NB、CBL、CDKN1B、CDKN1C、CEBPA、CELF2、CLDN6、CNN1、DUSP9、FEV、FOXA3、FOXF1、FOXO4、GLB1L2、HES7、HK2、HNF4A、HOXA13、HOXB9、HOXC13、IER5L、IKZF3、IRF1、ISL2、KMT2A、LHX1、MAML2、MAP2K3、MAP2K6、MAP4K3、MAP4K5、MEIS1、OSR2、PRTG、PTPN1、PTPN12、PTPN9、RUNX1T1、SLC38A2、SLC4A1、SLC6A9、SNAI1、UBASH3A、UBASH3B、ZBTB1、ZBTB10、ZNF318。

validation 孤立目标：CITED1、COL2A1、FOXL2、IGDCC3、MAP3K21、NIT1、POU3F2、PRDM1、PTPN13、RREB1、S1PR2、ZBTB25。

test 孤立目标：AHR、ATL1、CBARP、CNNM4、ELMSAN1、FOXA1、MAPK1、TBX2、TBX3、TP73。

| target_standard | split | detected_cells | pearson_degree | all_19_control_features_zero |
| --- | --- | --- | --- | --- |
| FOXF1 | train | 0 | 0 | True |
| HOXA13 | train | 0 | 0 | True |
| MAP2K6 | train | 0 | 0 | True |
| PTPN13 | validation | 0 | 0 | True |

各集合中位度均为0。孤立比例最大差 8.33 个百分点；固定集合大小、seed42的10000次标签置换：孤立比例差 p=0.8444，均值log1p度差 p=0.9867。本次未发现明显的集合度数分布差异；这些是探索性结构诊断，不是等价性检验。15/16个留出目标样本很少，且hub明显影响算术平均。不能据此重新划分目标或调整正式图。

完整104目标及每节点正负邻居、组件、1/2跳覆盖见 target-node-audit.tsv；全部候选的分集合覆盖见 candidate-target-coverage.tsv，逐目标邻居数见candidate-target-degrees.tsv。
