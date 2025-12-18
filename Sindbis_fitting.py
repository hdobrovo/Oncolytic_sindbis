import numpy as np
from scipy.integrate import odeint
from scipy.optimize import minimize
import pandas as pd
import matplotlib.pyplot as plt


def system(y, t, lamb, bet, delt, gamma, k, p, c, e):
    T, I, V, C = y
    dTdt = lamb * T - bet * T * V - (k) * C * T
    dIdt = bet * T * V - delt * I
    # dVdt = p * I - c * V
    dVdt = I * (p / (1 + e * C)) - c * V
    dCdt = V - gamma * C
    return [dTdt, dIdt, dVdt, dCdt]


def solve_ode(t, lamb, bet, delt, gamma, k, p, c, e):
    # T0 = 88.2962  # Initial condition
    T0 = vol[0]
    I0 = 0
    V0 = 0
    C0 = 0
    y0 = [T0, I0, V0, C0]
    T_first_values = []
    y1 = odeint(system, y0, np.linspace(0, t1[-1], 10 * (t1[-1] - 0) + 1), args=(lamb, bet, delt, gamma, k, 100, 10, e))
    T_first_values.extend(y1[:, 0] + y1[:, 1])

    y2_0 = y1[-1, :]
    # Manually add injected virus
    y2_0[2] = y2_0[2] + 10
    # Integrate equations after virus injection
    y2 = odeint(system, y2_0, np.linspace(t2[0], t2[-1], 10 * (t2[-1] - t2[0]) + 1),
                args=(lamb, bet, delt, gamma, k, 100, 10, e))
    T_first_values.extend(y2[1:, 0] + y2[1:, 1])
    y3_0 = y2[-1, :]
    # Manually add injected virus
    y3_0[2] = y3_0[2] + 10
    # Integrate equations after virus injection
    y3 = odeint(system, y3_0, np.linspace(t3[0], t3[-1], 10 * (t3[-1] - t3[0]) + 1),
                args=(lamb, bet, delt, gamma, k, 100, 10, e))
    T_first_values.extend(y3[1:, 0] + y3[1:, 1])

    y4_0 = y3[-1, :]
    # Manually add injected virus
    y4_0[2] = y4_0[2] + 10
    # Integrate equations after virus injection
    y4 = odeint(system, y4_0, np.linspace(t4[0], t4[-1], 10 * (t4[-1] - t4[0]) + 1),
                args=(lamb, bet, delt, gamma, k, 100, 10, e))
    T_first_values.extend(y4[1:, 0] + y4[1:, 1])
    # print('T Value',T)
    # T_first_values = [sub_array[0] for sub_array in T]
    # print('T_first_values:',T_first_values)
    return T_first_values


# def gaussian(x,amp,mean,stddev):
#   return amp * np.exp(-0.5 * ((x - mean) / stddev) ** 2.0)

def objective(params, t, vol):
    lamb, beta, delta, gamma, k, e = 10 ** params
    # beta, delta, gamma, k, p, c = params
    # lamb = 88.765
    # lamb = .1125
    # lamb = 86.013 #<-- best lambda so far
    # Integrate to first time point (until virus is injected)
    y1 = odeint(system, [T0, I0, V0, C0], t1, args=(lamb, beta, delta, gamma, k, 100, 10, e))
    # Calculate SSR for time points before virus injection
    y1log = np.log10(y1[:, 0] + y1[:, 1])
    ssr1 = np.sum((y1log - np.log10(vol[0:2])) ** 2)

    # Set initial values for after virus injection on Day 7
    # print('y1[-1] ', y1[-1])
    y2_0 = y1[-1, :]
    # Manually add injected virus
    y2_0[2] = y2_0[2] + 10**6
    # Integrate equations after virus injection
    y2 = odeint(system, y2_0, t2, args=(lamb, beta, delta, gamma, k, 100, 10, e))
    # Calculate SSR after virus injection
    y2log = np.log10(y2[1:, 0] + y2[1:, 1])
    ssr2 = np.sum((y2log - np.log10(vol[1:3])) ** 2)

    # Set values after 2nd virus injection on Day 9
    # print('y2[-1] ', y2[-1])
    y3_0 = y2[-1, :]
    y3_0[2] = y3_0[2] + 10**6
    # Integrate equations after virus injection
    y3 = odeint(system, y3_0, t3, args=(lamb, beta, delta, gamma, k, 100, 10, e))
    # Calculate SSR after virus injection
    y3log = np.log10(y3[1:, 0] + y3[1:, 1])
    ssr3 = np.sum((y3log - np.log10(vol[2:4])) ** 2)

    # Set values after 2nd virus injection on Day 11
    # print('y3[-1] ', y3[-1])
    y4_0 = y3[-1, :]
    y4_0[2] = y4_0[2] + 10**6
    # Integrate equations after virus injection
    y4 = odeint(system, y4_0, t4, args=(lamb, beta, delta, gamma, k, 100, 10, e))
    # Calculate SSR after virus injection
    y4log = np.log10(y4[1:, 0] + y4[1:, 1])
    ssr4 = np.sum((y4log - np.log10(vol[3:-1])) ** 2)

    df_y1 = pd.DataFrame(y1, columns=['T', 'E', 'I', 'V'])
    df_y2 = pd.DataFrame(y2, columns=['T', 'E', 'I', 'V'])
    df_y3 = pd.DataFrame(y3, columns=['T', 'E', 'I', 'V'])
    df_y4 = pd.DataFrame(y3, columns=['T', 'E', 'I', 'V'])

    df_y1 = df_y1.round(3)
    df_y2 = df_y2.round(3)
    df_y3 = df_y3.round(3)
    df_y4 = df_y4.round(3)

    print(ssr1 + ssr2 + ssr3 + ssr4)
    return ssr1 + ssr2 + ssr3 + ssr4


data = pd.read_csv('green_line.csv', header=None)
t = data.iloc[:, 0].values
vol = data.iloc[:, 1].values

# Time until virus injection
t1 = t[0:2]
# Times after first virus injection (note time of injection is included in both)
t2 = t[1:3]
# Times after second virus injection (note time of injection is included in both)
t3 = t[2:4]
# Times after third virus injection (note time of injection is included in both)
t4 = t[3:]

# Tumor volume until virus injection
v1 = vol[0:2]
# Tumor volume after first virus injection
v2 = vol[1:3]
# Tumor volume after second virus injection
v3 = vol[2:4]
# Tumor volume after third virus injection
v4 = vol[3:]

T0, I0, V0, C0 = vol[0], 0.0, 0.0, 0.0

#params = np.log10([0.489, 2.6396e-03, 2.5622e-01, 5.01, 0.376e-02, 4.871e03])  # lamb, beta, delta, gamma, k, p, c
#params = np.log10([0.62, 2.6395e-03, 2.5621e-01, 1, 0.375e-02, 4.841e03])
params = np.log10([.6018185, 2.6395e-03, 2.6251e-01, .5519, 0.375e-02, 4.842e03])

result = minimize(objective, params, args=(t, vol), method='Nelder-Mead')
print(t)
print("result is:")
print(result)
print(result.x)

lamb_opt, beta_opt, delta_opt, gamma_opt, k_opt, e_opvirt = 10 ** result.x
T_optimal = solve_ode(t, lamb_opt, beta_opt, delta_opt, gamma_opt, k_opt, 100, 10, e_opt)
print('T Optimal: ')
print(T_optimal)

plt.figure(figsize=(10, 6))

plt.plot(t, vol, 'o', label='Volume Growth')
plt.plot(np.linspace(t[0], t[-1], 10 * (t[-1] - t[0]) + 1), T_optimal, '-', label='Best Fit Line (ODE Solution)', color='green')
plt.title('Green Line Best Fit')
plt.xlabel('Time')
plt.ylabel('Volume')
plt.legend()
plt.show()
