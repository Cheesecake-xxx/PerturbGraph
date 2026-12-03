# performance

{
  "latency": {
    "single": {
      "samples": 5,
      "HTTP_mean_seconds": 0.06985417999967466,
      "model_mean_seconds": 0.005824219998612534
    },
    "ensemble": {
      "samples": 5,
      "HTTP_mean_seconds": 0.0547642999998061,
      "model_mean_seconds": 0.027935760001128074
    },
    "baseline": {
      "samples": 5,
      "HTTP_mean_seconds": 0.032279520001611675,
      "model_mean_seconds": 0.0002744400000665337
    }
  },
  "duration_seconds": 300.07800000000134,
  "memory_range_MiB": [
    335.5078125,
    346.10546875
  ],
  "RSS_change_from_30s_MiB": 0.04296875,
  "model_load_seconds_warm_file_cache": 2.387984900000447,
  "network": {
    "nodes": 2000,
    "drawCalls": 4,
    "renderedFrames": 36,
    "intervalMs": 1233,
    "note": "Headless Edge software-capable WebGL measurement; not a hardware FPS guarantee."
  }
}

连续61次预测持续约5分钟，另有15次模式计时；资源来自服务内部，API耗时包括HTTP和锁排队。同期有浏览器及后台验收负载，不是隔离吞吐基准。未观察到预热后持续增长，但不证明长期/多用户无泄漏。
