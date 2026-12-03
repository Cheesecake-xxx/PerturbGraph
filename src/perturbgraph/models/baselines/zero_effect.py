import numpy as np


class ZeroEffect:
    def fit(self,x,y):
        self.output_dim=y.shape[1]
        return self

    def predict(self,x):
        return np.zeros((len(x),self.output_dim),dtype=np.float32)

    @property
    def parameter_count(self):return 0
