import numpy as np
import matplotlib.pyplot as plt

def lotka_volterra(a, b, g, s, X0, Y0, t_max, dt):
    def dX_dt(X, Y): return g*X - a*X*Y          
    def dY_dt(X, Y): return -s*Y + b*X*Y         

    t = np.arange(0, t_max + dt, dt)
    X, Y = np.zeros_like(t), np.zeros_like(t)
    X[0], Y[0] = X0, Y0

    for i in range(len(t) - 1):
        k1x, k1y = dX_dt(X[i], Y[i]), dY_dt(X[i], Y[i])
        k2x, k2y = dX_dt(X[i] + dt*k1x/2, Y[i] + dt*k1y/2), dY_dt(X[i] + dt*k1x/2, Y[i] + dt*k1y/2)
        k3x, k3y = dX_dt(X[i] + dt*k2x/2, Y[i] + dt*k2y/2), dY_dt(X[i] + dt*k2x/2, Y[i] + dt*k2y/2)
        k4x, k4y = dX_dt(X[i] + dt*k3x,   Y[i] + dt*k3y),   dY_dt(X[i] + dt*k3x,   Y[i] + dt*k3y)
        X[i+1] = X[i] + dt*(k1x + 2*k2x + 2*k3x + k4x)/6
        Y[i+1] = Y[i] + dt*(k1y + 2*k2y + 2*k3y + k4y)/6

    return t, X, Y

# variant 5
t, X, Y = lotka_volterra(a=0.01, b=0.001, g=0.2, s=0.3, X0=100, Y0=40, t_max=200, dt=0.1)

# vartiant 6
t, X, Y = lotka_volterra(a=0.02, b=0.002, g=0.1, s=0.2, X0=100, Y0=40, t_max=200, dt=0.1)
