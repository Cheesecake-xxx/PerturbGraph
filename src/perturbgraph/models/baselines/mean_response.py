import numpy as np


class MeanResponse:
    def fit(self,x,y):
        self.mean=np.mean(y,axis=0,dtype=np.float64)
        return self

    def predict(self,x):return np.tile(self.mean,(len(x),1)).astype(np.float32)

    @property
    def parameter_count(self):return self.mean.size
