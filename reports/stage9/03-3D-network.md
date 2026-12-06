# 3D-network

GET /api/network只加载一次并在会话缓存。2000节点InstancedMesh，正负边各一组BufferGeometry LineSegments，选中关联高亮额外一组；节点大小来自真实度数。OrbitControls支持旋转缩放平移；Raycaster返回instanceId映射正式基因顺序，真实点击已验收。按绝对相关查询真实邻居，支持正负边显示和reset。确定性Fibonacci球仅作布局，绝非细胞空间或相关强度距离。离页释放几何、材质、观察器、控件和renderer。

运行观测：{"nodes": 2000, "drawCalls": 4, "renderedFrames": 36, "intervalMs": 1210, "note": "Headless Edge software-capable WebGL measurement; not a hardware FPS guarantee."}。无头Edge环境中观测帧数不作为所有设备FPS保证。WebGL失败显示明确错误，仍可搜索/查看邻居。
