import numpy as np
import torch
from torch import nn


class MLPResponse(nn.Module):
    """Small shared feature-to-response decoder, with a train-mean initial bias."""
    def __init__(self,input_dim,output_dim=2000,hidden=32,dropout=.2):
        super().__init__()
        self.layers=nn.Sequential(nn.Linear(input_dim,hidden),nn.ReLU(),nn.Dropout(dropout),nn.Linear(hidden,output_dim))
        nn.init.normal_(self.layers[-1].weight,std=.001)
        nn.init.zeros_(self.layers[-1].bias)

    def forward(self,x):return self.layers(x)

    def predict(self,x):
        self.eval()
        with torch.no_grad():return self(torch.as_tensor(np.asarray(x),dtype=torch.float32,device='cpu')).numpy()

    @property
    def parameter_count(self):return sum(p.numel() for p in self.parameters())
