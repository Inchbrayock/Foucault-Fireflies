"""
Program to solve the system of equations (1) for small amplitudes

dx/dt  = vx
dvx/dt = -goL*x - (gamma/m)*|vx|*vx
dy/dt  = vy
dvy/dt = -goL*y - (gamma/m)*|vy|*vy
"""

import numpy as np
import ODE_RK4
import matplotlib.pyplot as plt

# Parameters
g = 9.81                        # gravitational acceleration (m/s^2)
L = 67.0                        # length of the pendulum (m)
m = 28.0                        # mass of the pendulum (kg)
goL = g/L                       # g/L ratio (s^-2)
gamma = 0.0                     # friction parameter (kg/m)
V0 = [1, 0, 0, 0]               # initial condition [x0, vx0, y0, vy0] (m, m/s, m, m/s)
dt = 0.001                      # integration time step (s)
fig_dt = 0.01                   # time step for saved data (s)
omega = np.sqrt(goL)            # small-angle angular frequency (rad/s)
t0 = 0                          # start time (s)
t_end = 10*2*np.pi/omega        # end time: 10 periods (s)

###################################################################################
# The function describing the right hand side of the equation
# dV/dt = F(t,V)
# where V is a vector containing the current position (x,y) and corresponding
# speeds (vx,vy) of the pendulum in the order (x, vx, y, vy)
# It returns the right hand side of the equation
###################################################################################
def F(t, V):
    eq = np.array([0, 0, 0, 0], dtype=float)
    x  = V[0]
    vx = V[1]
    y  = V[2]
    vy = V[3]
    eq[0] = vx
    eq[1] = -goL*x - (gamma/m)*vx*abs(vx)
    eq[2] = vy
    eq[3] = -goL*y - (gamma/m)*vy*abs(vy)

    return eq

if __name__ == "__main__":

    ###################################################################################
    # 1D oscillation test (x=1, y=0, vx=vy=0, gamma=0)
    # Compare RK4 solution with exact cos(omega*t) and period
    ###################################################################################
    t_list, V_list = ODE_RK4.runge_kutta_2nd_order_system(F, V0, t0, t_end, dt, fig_dt)

    x_list = [val[0] for val in V_list]
    exact_values = np.cos([t*omega for t in t_list])

    # Plot x(t)
    plt.figure()
    plt.plot(t_list, x_list, label="RK4", linewidth=5)
    plt.plot(t_list, exact_values, "--", label="Exact", linewidth=4.5)
    plt.xlabel(r"$t$ (s)", fontsize=20)
    plt.ylabel(r"$x(t)$ (m)", fontsize=20)
    plt.xticks(fontsize=18)
    plt.yticks(fontsize=18)
    plt.tight_layout(rect=[0.02, 0, 0.98, 1], pad=0.5)
    plt.legend(loc="lower left", fontsize=16)
    plt.savefig("q2_x_of_t.pdf")
    plt.show()

    # Print the average value of a period of oscillation
    min_list, _ = ODE_RK4.get_min_max(t_list, x_list)
    t_list_min = [val[0] for val in min_list]
    print("T=", ODE_RK4.period(t_list_min))

    ###################################################################################
    # 2D motion trajectories (line, circle, ellipse)
    # Compare frictionless (gamma=0) and damped (gamma=0.25) motion
    ###################################################################################
    plt.rcParams.update({
        "font.size": 7,
        "axes.labelsize": 8,
        "axes.titlesize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 6,
        "axes.linewidth": 0.8,
        "lines.linewidth": 0.75,
    })

    cases = {
        r"$[1, 0, 0, 0]$":        [1, 0, 0, 0],
        r"$[1, 0, 0, \omega]$":   [1, 0, 0, omega],
        r"$[1, 0, 0, \omega/2]$": [1, 0, 0, 0.5 * omega],
    }

    W = 5.4
    fig, axes = plt.subplots(1, 3, figsize=(W, 2.4))

    for ax, (name, V0_case) in zip(axes, cases.items()):
        gamma = 0.0
        t_list, V_list = ODE_RK4.runge_kutta_2nd_order_system(
            F, V0_case, t0, t_end, dt, fig_dt)
        ax.plot([v[0] for v in V_list], [v[2] for v in V_list],
                label=r"$\gamma=0$")

        # Nonzero friction to show damping over 10 periods
        gamma = 0.25
        t_list, V_list = ODE_RK4.runge_kutta_2nd_order_system(
            F, V0_case, t0, t_end, dt, fig_dt)
        ax.plot([v[0] for v in V_list], [v[2] for v in V_list],
                "--", label=rf"$\gamma={gamma}$")

        ax.plot(V0_case[0], V0_case[2], "go", label="Start")
        ax.set_title(name)
        ax.set_xlabel(r"$x$ (m)")
        ax.set_ylabel(r"$y$ (m)")
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlim(-1.2, 1.2)
        ax.set_ylim(-1.2, 1.2)
        ax.set_xticks([-1, 0, 1])
        ax.set_yticks([-1, 0, 1])
        ax.grid(True, linewidth=0.5, alpha=0.4)

        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=3,
                  frameon=False, handlelength=1.2, columnspacing=0.8)

    plt.tight_layout(rect=[0, 0.1, 1, 1])
    plt.savefig("q2_trajectories_friction.pdf", bbox_inches="tight")
    plt.show()
