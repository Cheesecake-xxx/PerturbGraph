# 模型版本与权重核验

本报告只评价预先冻结的19个模型实例：4个基线、3架构×5种子。15个测试目标等权，2000基因顺序固定；没有训练、调参、早停或选择最佳测试种子。

| run | seed | checkpoint_sha256 | best_validation_epoch | validation_reproduction_max_difference |
| --- | --- | --- | --- | --- |
| zero-effect | 42 | 90c53dd83a0e999f7929a3c01ae72cba370a4971e012b017b145097885b601bd | 未定义/不适用 | 0.000000 |
| mean-response | 42 | 1c3b4bedc76cea4bb789f704912fb9d89625e9e4b4143202f8826056065a0443 | 未定义/不适用 | 0.000000 |
| ridge | 42 | d5959e802acc6158b8b0c85b04e60a2d0aacb8b82654cfdd6933d608a550a213 | 未定义/不适用 | 0.000000 |
| mlp | 42 | 947e53fe3e60edff91e70ff2b9d991d2dfd127e2001d1e89f59bb8be9d052e37 | 未定义/不适用 | 0.000000 |
| full_signed-seed17 | 17 | be1db3f810f4f2844be329e589d56f4ecaabe623f6695564977790d212dd6980 | 300.000000 | 0.000000 |
| full_signed-seed29 | 29 | fde4aad8c61d92d3f47d94e3d6cafd8c6709a5dd663a568fb34a2063940640c2 | 225.000000 | 0.000000 |
| full_signed-seed43 | 43 | 7be2702a62da39741357a48a788607f0a9cf36e54616806274cd75094081140c | 226.000000 | 0.000000 |
| full_signed-seed71 | 71 | a5c2c41b54d2f933c435c37096f159da53a4065dea9f6a1fddded2ca9cf19c13 | 300.000000 | 0.000000 |
| full_signed-seed101 | 101 | 77969f401f68ac64341be05993b75f4eac357545c14b99a02ca8b924dd0ccc50 | 137.000000 | 0.000000 |
| no_graph-seed17 | 17 | 30a8ac0a80a6fc7291bae264c72b5c655da6fb13df6982ccabf4771b9c31eac8 | 295.000000 | 0.000000 |
| no_graph-seed29 | 29 | 42d0be2c697b1875d80910f33ee8f9082ce309665106b31f51430b83aa23fddc | 139.000000 | 0.000000 |
| no_graph-seed43 | 43 | 307c74116b1f40393bc6814520a722da8905a9cc985849f5ed4901ae4e068b93 | 222.000000 | 0.000000 |
| no_graph-seed71 | 71 | e0c4abd176d6d3fe04f0b6f184590c74a848cc14fed5354628aa18c4fea1c456 | 139.000000 | 0.000000 |
| no_graph-seed101 | 101 | 314bcf4dbf8a55d338fcadc725038eff4f15821a8cfa1d9731f606ec3b1894c3 | 102.000000 | 0.000000 |
| positive_only-seed17 | 17 | 9ad3016220db3ba6266fde5329267430f8f8f30c1328a55359ebf43f7334d9cd | 292.000000 | 0.000000 |
| positive_only-seed29 | 29 | 85ee48f932ccc08b647e7fe0cd7ad81370e0a0cca2cdedfb5f9159dc03926917 | 245.000000 | 0.000000 |
| positive_only-seed43 | 43 | 1b3b3295af63f5d7b2a001c6649cf924b200ef7024d0bf0d5ccc6d62cc812434 | 187.000000 | 0.000000 |
| positive_only-seed71 | 71 | 051f2a8f557cbee4e4066d22f96274c0d07cc2e260e0d244866a6194cb7cc063 | 300.000000 | 0.000000 |
| positive_only-seed101 | 101 | 71bacfb1fe74c73602d710f6e95d9603a1a8a780564c75d6738c78572636fbc5 | 119.000000 | 0.000000 |

完整文件路径和参数口径见frozen-model-versions.tsv。全部权重在开封前与阶段3/6A manifest校验，验证预测重新生成；图模型逐元素精确一致。基线沿用已保存的模型，MLP的选择规则来自阶段3，图模型来自阶段6A验证MAE；没有在测试上统一重选epoch。

模型、基因面板、图和Scaler的版本以freeze.json中的完整SHA256映射为准，图模型训练源码版本为0fb49b96d5f2e57d608e9ec1d677a1913d9ebfe6c407cd34437592119bd82b25。阶段6A全部训练日志和归档源码已核对，未修改。基线Mean-response的2000项是冻结训练统计量；不能与GNN可训练参数量混淆。
