# startup-record

{
  "cold_start_ports_initially_free": true,
  "records": [
    {
      "service": "backend",
      "pid": 13528,
      "command": [
        "D:\\生物信息\\PerturbGraph\\backend\\.venv\\Scripts\\python.exe",
        "D:\\生物信息\\PerturbGraph\\scripts\\serve_backend.py"
      ],
      "working_directory": "D:\\生物信息\\PerturbGraph",
      "ready_seconds": 21.708217300001706,
      "health": {
        "status": "ok",
        "device": "cpu",
        "models_loaded": true,
        "data_loaded": true,
        "full_checkpoint_count": 5
      },
      "launcher_RSS_MiB_not_service": 4.3203125
    },
    {
      "service": "frontend",
      "pid": 26116,
      "command": [
        "D:\\nodejs\\node.EXE",
        "D:\\生物信息\\PerturbGraph\\frontend\\node_modules\\vite\\bin\\vite.js",
        "--host",
        "127.0.0.1",
        "--port",
        "5173"
      ],
      "working_directory": "D:\\生物信息\\PerturbGraph\\frontend",
      "ready_seconds": 1.3268970999997691,
      "health": "HTTP 200",
      "launcher_RSS_MiB_not_service": 88.6171875
    }
  ],
  "python_base": "D:\\anacondause\\envs\\perturbgraph-cpu\\python.exe",
  "RSS_note": "Windows venv launcher is not the Uvicorn worker. Use in-process backend-memory and runtime-stability RSS; launcher values are not model memory."
}

从无监听服务启动，命令与工作目录实记于startup.json。Windows venv启动器不是服务进程，因此其RSS明确排除；实际内存来自服务内采样。启动关闭完整复验见startup-check.json；一键命令为backend/.venv/Scripts/python.exe scripts/run_system.py。
