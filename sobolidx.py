import numpy as np
from scipy.stats import sobol_indices, uniform

rng = np.random.default_rng()
def cond1(x):
    b, d, p, c, l, k, e, g = x
    Del = c + d + g
    A = e*l+k+b*g
    F = k+b*g
    p1 = e/A+b/F
    p2 = e*c*l/A+d+c
    cond = g*p1*p2/(Del)
    return cond
    
def cond2(x):
    b, d, p, c, l, k, e, g = x
    Del = c + d + g
    A = e*l+k+b*g
    F = k+b*g
    p1 = e/A+b/F
    p2 = e*c*l/A+d+c
    cond = g*p1*p2/Del-c*l*g*d*(g*b**2+e*g*b+e*l*b+b*k+e*k)**2/(A**2*F**2*Del**2)
    return cond    


#b d p c l k e g
#par = [4.02e-3/1e5, 5.69e-2, 10*1e5, 10, 0.294, 6.93e-4/1e5, 0.344, 1.01] #SINV
#par = [0.509/1e5, 9.26e-2, 10*1e5, 10, 0.436, 1.51e-12/1e5, 1.7e3, 0.783] #GMCSF
#par = [1.70/1e5, 8.22e-2, 10*1e5, 10, 0.389, 0.267/1e5, 1.85e4, 1.00] #IL12
#par = [2.98/1e5, 0.123, 10*1e5, 10, 0.414, 0.342/1e5, 4.6e4, 0.848] #IL7
#par = [1.25/1e5, 0.163, 10*1e5, 10, 0.327, 5.68e-8/1e5, 2.18e4, 6.38] #GMSCF/IL12
#par = [0.39/1e5, 0.203, 10*1e5, 10, 0.303, 1.29e-4/1e5, 4.23e2, 1.96] #GMSCF/IL17
par = [0.39/1e5, 0.203, 10*1e5, 10, 0.303, 1.29e-4/1e5, 4.23e2, 1.96] #IL12/IL17

print(cond1(par))
print(cond2(par))
indices = sobol_indices(func=cond1, n=1024, dists=[uniform(loc=par[0]*.9, scale=par[0]*.2), uniform(loc=par[1]*.9, scale=par[1]*.2), uniform(loc=par[2]*.9, scale=par[2]*.2), uniform(loc=par[3]*.9, scale=par[3]*.2), uniform(loc=par[4]*.9, scale=par[4]*.2), uniform(loc=par[5]*.9, scale=par[5]*.2), uniform(loc=par[6]*.9, scale=par[6]*.2), uniform(loc=par[7]*.9, scale=par[7]*.2)])
print(indices.first_order)
print(indices.total_order)

