from sklearn.linear_model import Ridge


class RidgeResponse:
    def __init__(self,alpha=100):
        self.model=Ridge(alpha=alpha,solver='svd',fit_intercept=True)

    def fit(self,x,y):
        self.model.fit(x,y)
        return self

    def predict(self,x):return self.model.predict(x)

    @property
    def parameter_count(self):return self.model.coef_.size+self.model.intercept_.size
