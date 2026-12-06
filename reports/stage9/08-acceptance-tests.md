# acceptance-tests

6项工具/API单元测试通过，2条真实浏览器长流程通过。覆盖首页真实2000节点、搜索详情、3D点击/旋转缩放/显隐/reset、一次网络获取、FOXF1真实集成、单种子29、Mean-response、全部分析图、原值CSV、模型测试MAE0.033154展示、PTPN13真实解释与ARID1A unavailable、手机/平板布局。另一流程中止API请求验证错误与retry。页面无运行时异常。原始记录unit-results.json、playwright-results.json，构建日志build.log，截图为真实应用。首次浏览器启动被沙箱/临时目录问题阻止，未算通过；隔离项目临时目录并在授权环境启动后完成真实验收。
