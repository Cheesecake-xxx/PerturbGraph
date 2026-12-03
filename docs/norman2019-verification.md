# Norman 2019 filtered：下载前核验

> 历史快照：以下是下载前的证据状态。用户随后批准下载，本地文件已完成校验和只读审计；当前结果见 `reports/data-audit/README.md`，不再将下文待核验项当成当前状态。

核验日期：2026-12-03（Asia/Shanghai）。本次没有下载或读取目标 h5ad 内容。

## 证据分级

- A：Zenodo 官方 API 的固定版本文件记录，见 `reports/evidence/zenodo-13350497-selected.json`。
- B：scPerturb 官方元数据行，见 `reports/evidence/scperturb-norman-metadata.json`。
- C：scPerturb 官方处理 notebook 的代码和历史输出，见 `reports/evidence/scperturb-source-excerpts.json`。
- D：下载后对目标 h5ad 的实际检查。本阶段尚未进行，不能把 A/B/C 当成 D。

## 文件和来源

| 项目 | 核验结果 |
|---|---|
| 版本 | scPerturb RNA/protein 汇编 v1.4，固定记录 13350497 |
| 固定版本 DOI | https://doi.org/10.5281/zenodo.13350497 |
| 文件 | `NormanWeissman2019_filtered.h5ad` |
| 官方 API 内容地址 | https://zenodo.org/api/records/13350497/files/NormanWeissman2019_filtered.h5ad/content |
| 网页下载地址 | https://zenodo.org/records/13350497/files/NormanWeissman2019_filtered.h5ad?download=1 |
| 精确字节数（A） | 698680199，约 698.7 MB / 666.3 MiB |
| 官方校验（A） | `md5:c870e6967d91c017d9da827bab183cd6` |
| 数据汇编许可（A） | CC BY 4.0；保留 scPerturb 和原始研究引用 |
| 原始论文 | Norman et al., Science 2019, 365(6455):786–793；DOI https://doi.org/10.1126/science.aax4438；PMID 31395745 |
| 原始数据入口 | GEO GSE133344，https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344 |
| 细胞系（B/C） | K562 |
| 干预类型（B） | CRISPRa；C 中 `perturbation_type` 仅写作 `CRISPR`，不能仅凭该字段判断 i/a |
| 细胞数（B，C 历史原始标签表输出也支持） | 111445；目标文件 `n_obs` 待 D 核验 |
| 扰动条件数（B） | 236；是否包含 control、各类别的实际统计待 D 核验 |
| 总基因数 | 待 D 核验；3233 是每细胞检出基因数中位数，不能作为 `n_vars` |

官方元数据 B 仍指向记录 10044268。本项目固定使用较新的 v1.4 记录 13350497；B 的规模统计尚未在该目标文件上复核，不掩盖版本来源差异。

## 标签定义：来自处理代码，不是目标文件实读

代码快照 commit：`b69f72a070a92bcbaf41e7f9897b11598109ab48`。

- [处理 notebook](https://github.com/sanderlab/scPerturb/blob/b69f72a070a92bcbaf41e7f9897b11598109ab48/dataset_processing/notebooks/data_processing_JS.ipynb)，零起算 cells 44–48。
- [标签读取 notebook](https://github.com/sanderlab/scPerturb/blob/b69f72a070a92bcbaf41e7f9897b11598109ab48/dataset_processing/notebooks/data_access_and_preprocessing_JS.ipynb)，零起算 cells 34–37。

`identify_pert` 先取原始 guide 字符串在 `__` 前的部分，再按 `_` 分解；`NegCtrl` 前缀代表非靶向位置。

| 代码中的情况 | 写入 `perturbation` 的规则 |
|---|---|
| 两个 NegCtrl 位置 | `control` |
| 一个 NegCtrl 位置、一个目标 | 目标基因符号，例如历史标签 `ARID1A_NegCtrl0__ARID1A_NegCtrl0` 被映射为 `ARID1A` |
| 无 NegCtrl 位置 | 保留按 `_` 连接的目标，例如 `SET_KLF1` |
| `no_reads_found` | 同样映射为 `control`，这是需要单独审查的关键情况 |

原始 `guide_identity` 被改名为 `guide_id`，其中 `__` 被改为 `;`。不能把这个复合标识直接视为唯一 sgRNA 序列或一个 guide。

后续单基因/组合区分应同时检查 `perturbation` 和 `guide_id`：移除已确认的非靶向位置后，按不同目标基因计数，1 个为单目标、2 个为双目标；对未知格式、重复目标、缺失值单独处理，不能只用是否含下划线进行分类。此处只制定核验方法，未实施正式数据解析。

**对照风险：**不能无条件把全部 `perturbation == control` 当成有证据的非靶向对照。代码会将无 guide 读数的 `no_reads_found` 也并入 control；下载后须用 `guide_id` 追溯并分别统计，优先保留明确的双 NegCtrl 对照。当前无法确认这种情况在目标文件中是否实际出现及其数量。

## obs / var 字段证据

原始 filtered 标签表的历史输出显示 111445 行，列为：

`cell_barcode, guide_identity, read_count, UMI_count, coverage, gemgroup, good_coverage, number_of_cells`。

处理代码执行后预期：

- `obs` 保留：`read_count, UMI_count, coverage, gemgroup, good_coverage, number_of_cells`。
- 改名/新增：`guide_id, perturbation, tissue_type, cell_line, cancer, disease, perturbation_type, celltype, organism`。
- `obs` 索引名：`cell_barcode`；代码移除 barcode 的 `-` 后缀，下载后要检查是否重复以及是否被后续步骤修正。
- `var` 索引名：`gene_symbol`；代码保留的基因 ID 列写作 **`ensemble_id`**（沿用官方代码拼写，不能擅自当成 `ensembl_id`）。

以上是 C 的处理预期，不是目标 h5ad 的完整字段清单。后续整理/质控可能增加、改名或移除字段。

| 字段问题 | 当前结论 |
|---|---|
| guide 是否存在 | C 明确产生 `guide_id`；D 待核验 |
| batch 是否存在 | C 有 `gemgroup`，未见明确创建 `batch`；不能将 gemgroup 直接等同独立生物重复 |
| control 是否存在 | C 使用 `perturbation` 的值 `control`；未见明确创建独立布尔 `control` 列 |
| 目标文件完整 obs / var / uns / layers / raw | D 待核验 |
| 稀疏类型、dtype、计数/归一化状态 | D 待核验，不能凭文件名判断 |

## 下载授权后的操作

1. 重新读取固定记录元数据，确认文件名、字节数、MD5 未变。
2. 从 A 中的官方内容地址流式下载到 `data/raw/NormanWeissman2019_filtered.h5ad.part`；不加载进内存，不下载其他数据。
3. 分块计算 MD5，并检查精确字节数；两者通过后再改为正式 `.h5ad` 文件名。
4. 只读检查 HDF5/AnnData 结构、`n_obs/n_vars`、完整字段、标签值及其数量、guide/control/gemgroup 和矩阵编码；不进行模型训练。
5. 保存本地 SHA256、文件实读审计和来源记录，更新 manifest；检查 Git 仍忽略原始文件。

本阶段仅保存步骤，没有执行以上大文件下载，也没有提供会自动触发下载的代码。
