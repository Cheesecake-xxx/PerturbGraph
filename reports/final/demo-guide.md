# 现场演示（约8分钟）

1. 用启动器从无服务状态启动，等待两项ready；打开5173，展示真实2000基因/4596边/5665参数和API状态。
2. Gene Network搜索ARID1A，展示详情、正负邻居、旋转/缩放/平移/Reset；说明空间布局非细胞坐标。
3. Simulator选择ARID1A默认五种子Predict，展示2000维和耗时；可切单种子17、Mean-response对比推理接口，不声称新性能实验。
4. Expression Analysis展示热图/方向Top20/直方图，筛PTPN13，导出CSV核对原数值，点击基因查看真实详情。
5. 用FOXF1展示零特征与孤立警告。
6. Model Center展示单层双通道+self+全局条件；切validation/test，明确Mean-response更优。选择PTPN13看已有解释，再选ARID1A展示unavailable。
7. 说明预测不是实验确证、种子SD不是置信区间、集成没有独立测试成绩。结束Ctrl+C停止两个子服务。

若首次启动失败，检查环境、制品包、8000/5173占用；若WebGL不可用，不伪装3D成功，可仍演示查询与预测并说明设备限制。真实截图在screenshots/，不使用伪造画面。
