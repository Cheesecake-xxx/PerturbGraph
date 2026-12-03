import copy,random,time,threading
import numpy as np
import psutil
import torch
from torch import nn
from perturbgraph.models.baselines.mlp import MLPResponse


def seed_cpu(seed):
    random.seed(seed);np.random.seed(seed);torch.manual_seed(seed)
    torch.set_num_threads(4);torch.use_deterministic_algorithms(True)


def fit_mlp(x,y,x_val,y_val,hidden=32,weight_decay=.01,seed=42,max_epochs=500,patience=30,dropout=.2,lr=.001):
    """Full-batch training; validation macro RMSE selects an early-stop checkpoint."""
    seed_cpu(seed);model=MLPResponse(x.shape[1],y.shape[1],hidden,dropout).cpu()
    with torch.no_grad():model.layers[-1].bias.copy_(torch.as_tensor(y.mean(axis=0),dtype=torch.float32))
    optimizer=torch.optim.AdamW(model.parameters(),lr=lr,weight_decay=weight_decay)
    tx=torch.as_tensor(x,dtype=torch.float32);ty=torch.as_tensor(y,dtype=torch.float32)
    history=[];best=float('inf');best_state=None;best_epoch=0;waiting=0
    for epoch in range(1,max_epochs+1):
        model.train();optimizer.zero_grad();loss=nn.functional.mse_loss(model(tx),ty);loss.backward();optimizer.step()
        pred=model.predict(x_val);score=float(np.sqrt(np.mean((pred-y_val)**2,axis=1)).mean())
        history.append({'epoch':epoch,'train_MSE':float(loss.detach()),'validation_macro_RMSE':score})
        if score<best-1e-8:
            best=score;best_epoch=epoch;best_state=copy.deepcopy(model.state_dict());waiting=0
        else:waiting+=1
        if waiting>=patience:break
    model.load_state_dict(best_state);model.eval()
    return model,{'best_epoch':best_epoch,'epochs_run':len(history),'history':history,'selection_metric':best}


class ResourceMonitor:
    """Sample absolute process RSS; includes common runtime, not isolated model memory."""
    def __enter__(self):
        self.process=psutil.Process();self.baseline=self.process.memory_info().rss;self.peak=self.baseline
        self.stop=threading.Event();self.start=time.perf_counter()
        def watch():
            while not self.stop.wait(.01):self.peak=max(self.peak,self.process.memory_info().rss)
        self.thread=threading.Thread(target=watch,daemon=True);self.thread.start();return self

    def __exit__(self,*args):
        self.peak=max(self.peak,self.process.memory_info().rss);self.stop.set();self.thread.join()
        self.result={'elapsed_seconds':time.perf_counter()-self.start,'baseline_RSS_MiB':self.baseline/2**20,
                     'sampled_peak_RSS_MiB':self.peak/2**20,'sampled_increment_RSS_MiB':(self.peak-self.baseline)/2**20}
