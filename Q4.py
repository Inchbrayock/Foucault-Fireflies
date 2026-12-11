"""
Program to solve the system of equations (3) for different initial conditions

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
t_end = 60        # end time (s)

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

    # Run for initial conditions [1, 0, 0, 0] and [1, 0.1, 0, 0.1]
    V0_list = [[1, 0, 0, 0], [1, 0.1, 0, 0.1]]

    # Run for L = 2 m
    plt.figure()
    for V0 in V0_list:
        t_list, V_list = ODE_RK4.runge_kutta_2nd_order_system(F, V0, t0, t_end, dt, fig_dt)
        x_list = [val[0] for val in V_list]
        y_list = [val[2] for val in V_list]
        if V0[1] == 0:
            plt.plot(x_list, y_list, label=r"$x$ = 1, $y$ = $\dot{x}$ = $\dot{y}$ = 0")
        else:
            plt.plot(x_list, y_list, label=r"$x$ = 1, $y$ = 0, $\dot{x}$ = $\dot{y}$ = 0.1")
            
    # Plot x, y trajectory for L = 2 m
    plt.xlabel(r"$x$ (m)", fontsize=18)
    plt.ylabel(r"$y$ (m)", fontsize=18)
    plt.title(r"Trajectory $(x, y)$ for $L = 2$ m", fontsize=18)
    plt.axis("equal")
    plt.xticks([-1.0, -0.5, 0.0, 0.5, 1.0], fontsize=18)
    plt.yticks(fontsize=18)
    plt.legend(fontsize=14, loc="best")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("q4_trajectory_L2.pdf")
    plt.show()

    # Run for L = 67 m
    L = 67
    dt = 0.02
    fig_dt = 0.02
    t_end = 350

    plt.figure()
    for V0 in V0_list:
        t_list, V_list = ODE_RK4.runge_kutta_2nd_order_system(F, V0, t0, t_end, dt, fig_dt)
        x_list = [val[0] for val in V_list]
        y_list = [val[2] for val in V_list]
        if V0[1] == 0:
            plt.plot(x_list, y_list, label=r"$x$ = 1, $y$ = $\dot{x}$ = $\dot{y}$ = 0")
        else:
            plt.plot(x_list, y_list, label=r"$x$ = 1, $y$ = 0, $\dot{x}$ = $\dot{y}$ = 0.1") 

    # Plot x, y trajectory for L = 67 m
    plt.xlabel(r"$x$ (m)", fontsize=18)
    plt.ylabel(r"$y$ (m)", fontsize=18)
    plt.title(r"Trajectory $(x, y)$ for $L = 67$ m", fontsize=18)
    plt.axis("equal")
    plt.xticks(fontsize=18)
    plt.yticks(fontsize=18)
    plt.legend(fontsize=14, loc="best")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("q4_trajectory_L67.pdf")
    plt.show()
