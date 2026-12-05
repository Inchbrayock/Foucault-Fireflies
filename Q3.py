"""
Program to solve the system of equations (3) for large amplitudes

dx/dt  = vx
dvx/dt = -(x/L^2)*((L^2*(vx^2+vy^2)-(x*vy-y*vx)^2)/(L^2-x^2-y^2))-(g/L^2)*x*(L^2-x^2-y^2)^(1/2)-(gamma/m)*|vx|*vx
dy/dt  = vy
dvy/dt = -(y/L^2)*((L^2*(vx^2+vy^2)-(x*vy-y*vx)^2)/(L^2-x^2-y^2))-(g/L^2)*y*(L^2-x^2-y^2)^(1/2)-(gamma/m)*|vy|*vy
"""

import numpy as np
import ODE_RK4
import matplotlib.pyplot as plt

# Parameters
g = 9.81          # gravitational acceleration (m/s^2)
L = 2             # length of the pendulum (m)
m = 28            # mass of the pendulum (kg)
gamma = 0         # friction parameter
dt = 0.001        # integration time step (s)
fig_dt = 0.005    # time step for saved data (s)
t0 = 0            # start time (s)
t_end = 30        # end time (s)

#####################################################
# The function describing the right hand side of the equation
# dV/dt = F(t,V)
# where V is a vector containing the current position (x,y) and corresponding
# speeds (vx,vy) of the pendulum in the order (x, vx, y, vy)
# It returns the right hand side of the equation
####################################################
def F(t, V):
    eq = np.array([0, 0, 0, 0], dtype=float)
    x  = V[0]
    vx = V[1]
    y  = V[2]
    vy = V[3]

    ang = x*vy - y*vx
    z2 = L*L - x*x - y*y
    term = (L*L*(vx*vx + vy*vy) - ang*ang)/z2 + g*np.sqrt(z2)

    eq[0] = vx
    eq[1] = -(x/(L*L))*term - (gamma/m)*abs(vx)*vx
    eq[2] = vy
    eq[3] = -(y/(L*L))*term - (gamma/m)*abs(vy)*vy

    return eq

if __name__ == "__main__":

    # Test different amplitudes for L = 2 m
    T0_2 = 2 * np.pi * np.sqrt(L / g)
    x0_list_2 = [0.05, 0.4, 0.8, 1, 1.2, 1.5, 1.75, 1.9]
    theta_list_2 = []
    T_ratio_list_2 = []

    plt.figure()
    for x0 in x0_list_2:
        V0 = [x0, 0, 0, 0]
        t_list, V_list = ODE_RK4.runge_kutta_2nd_order_system(F, V0, t0, t_end, dt, fig_dt)
        x_list = [val[0] for val in V_list]
        min_list, max_list = ODE_RK4.get_min_max(t_list, x_list)
        t_list_max = [val[0] for val in max_list]
        T = ODE_RK4.period(t_list_max)
        theta_list_2.append(np.degrees(np.arcsin(x0 / L)))
        T_ratio_list_2.append(T / T0_2)
        print("L=2 m, x0=", x0, "T=", T)

        if x0 == 0.05 or x0 == 1.5 or x0 == 1.9:
            x_list_norm = [x / x0 for x in x_list]
            plt.plot(t_list, x_list_norm, label=r"$x_0$ = " + str(x0) + r" m ($T$ = " + str(round(T, 3)) + " s)")

    # Plot normalized x(t)
    plt.xlim(0, 12.5)
    plt.xlabel(r"$t$ (s)", fontsize=18)
    plt.ylabel(r"$x(t) / x_0$", fontsize=18)
    plt.xticks(fontsize=18)
    plt.yticks(fontsize=18)
    plt.title(r"Normalized $x(t)$ for $L = 2$ m", fontsize=18)
    plt.legend(fontsize=14)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("q3_normalized_x.pdf")
    plt.show()

    # Test different amplitudes for L = 67 m
    L = 67
    dt = 0.02
    fig_dt = 0.02
    t_end = 200
    T0_67 = 2 * np.pi * np.sqrt(L / g)
    x0_list_67 = [1, 10, 30, 45, 58, 63]
    theta_list_67 = []
    T_ratio_list_67 = []

    for x0 in x0_list_67:
        V0 = [x0, 0, 0, 0]
        t_list, V_list = ODE_RK4.runge_kutta_2nd_order_system(F, V0, t0, t_end, dt, fig_dt)
        x_list = [val[0] for val in V_list]
        min_list, max_list = ODE_RK4.get_min_max(t_list, x_list)
        t_list_max = [val[0] for val in max_list]
        T = ODE_RK4.period(t_list_max)
        theta_list_67.append(np.degrees(np.arcsin(x0 / L)))
        T_ratio_list_67.append(T / T0_67)
        print("L=67 m, x0=", x0, "T=", T)

    # Plot period growth with oscillation amplitude
    theta_theory = np.linspace(0, np.radians(75), 200)
    T_theory = 1 + (1/16)*theta_theory**2 + (11/3072)*theta_theory**4 + (173/737280)*theta_theory**6

    plt.figure()
    plt.plot(np.degrees(theta_theory), T_theory, "k-", label="Perturbation theory")
    plt.plot(theta_list_2, T_ratio_list_2, "o", label=r"Simulation ($L = 2$ m)")
    plt.plot(theta_list_67, T_ratio_list_67, "s", label=r"Simulation ($L = 67$ m)")
    plt.xlabel(r"Initial angle $\theta_0$ (deg)", fontsize=18)
    plt.ylabel(r"Period ratio $T / T_0$", fontsize=18)
    plt.xticks(fontsize=18)
    plt.yticks(fontsize=18)
    plt.title("Period growth with oscillation amplitude", fontsize=18)
    plt.legend(fontsize=14)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("q3_period_growth.pdf")
    plt.show()
