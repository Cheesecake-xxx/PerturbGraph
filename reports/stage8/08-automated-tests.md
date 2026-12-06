# automated-tests

18项实际自动化测试通过，原始JUnit见tests.xml。包含并发一致性、不重复加载、模型与均值/排名对齐及禁止读取测试/表达归档的审计钩子。另以真实Uvicorn进程进行health和predict检查，见live-http.json。测试工具有Starlette关于httpx后续迁移的弃用提示，不影响当前验收；未修改科研环境依赖。
