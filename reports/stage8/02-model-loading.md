# model-loading

已核对固定2000节点、19维对照描述和冻结Scaler；不重算SVD/HVG/图。五个artifacts/stage6/full_signed-seed*.pt在启动加载，seed为17/29/43/71/101；eval+inference_mode，CPU线程4。源代码和推理输入SHA核验，训练缓存不作为部署依赖。Mean-response复用旧joblib。
