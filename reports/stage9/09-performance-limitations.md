# performance-limitations

图和图表按需加载；初始主JS约246kB（构建精确大小见build.log），Three.js与ECharts分别约563/568kB，Vite保留>500kB提示，不隐藏警告。图绘制像素比≤1.5、约30fps节奏；本机headless实测见network-runtime.json，未承诺60fps或所有GPU兼容。后端为同步CPU锁调度，本阶段未改服务性能。只支持现代WebGL浏览器；Linux和Safari未实机验证。没有持久历史/用户认证/跨会话比较，后端也未提供对应API。本阶段未进入阶段10。
