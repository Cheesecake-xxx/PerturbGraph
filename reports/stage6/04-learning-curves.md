# 训练和验证曲线

每一格对应一种固定模式和种子，虚线为恢复的最佳epoch。训练图使用log纵轴，验证图为原始MAE。

![训练MSE](figures/training-loss.png)

![验证MAE](figures/validation-mae.png)

同名SVG可导出，原始点值位于各run的history.tsv。曲线下降仅表示优化过程，不意味着泛化优于基线。
