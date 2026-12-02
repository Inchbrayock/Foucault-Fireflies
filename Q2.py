#
"""
A sample program to solve the system of equations

dx/dt  = vx
dvx/dt = -goL*x-gamma*vx*vx
dy/dt  = vy
dvy/dt = -goL*y-gamma*vy*vy

@author: Bernard
"""

import numpy as np
import ODE_RK4 
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 7,
    "axes.labelsize": 8,
    "axes.titlesize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 6,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.0,
})

# variables
g = 9.81
L = 67.0
m = 28.0
R = 0.09
goL = g/L        # g/L where L is the length of the pendulum
gamma = 0.0      # friction parameter
mass = 1.0        # mass
V0 = [1,0,0,0] # the initial condition [x0,vx0,y0,vy0]
dt = 0.001
fig_dt = 0.01
omega = np.sqrt(goL)
t0 = 0
t_end = 10 * 2*np.pi/omega


#####################################################
# The function describing the right and side of the equation
# dV/dt = F(t,V)
# where V is a vector containing the current position (x,y) and corresponding
# speeds (vx,vy)of the pendulum in the order (x, vx, y, vy)
# It returns the right hand side of teh equation
####################################################
def F(t,V):
    eq = np.array([0,0,0,0], dtype=float)
    x  = V[0]
    vx = V[1]
    y  = V[2]
    vy = V[3]
    eq[0] = vx
    eq[1] = -goL*x-(gamma/mass)*vx*abs(vx)
    eq[2] = vy
    eq[3] = -goL*y-(gamma/mass)*vy*abs(vy)
    
    return eq

if __name__ == "__main__":

  # This is the line that performs the integration of the equation
  # F : the right hand side of the equation
  # V0: the intial condition (x0,vx0,y0,vy0)
  # t0 : the initial time, usuaully 0
  # t_end : when to stop the integration
  # dt : the integration time step.
  # fig_dt : the time intervals between data output for figures.
  # The values returned:
  # t_list : the time values at which data for a graph has been saved
  # V_list : the values saved for graphics: as a list off [x, vx, y, vy ]   
    
  t_list, V_list =  ODE_RK4.runge_kutta_2nd_order_system(F, V0, t0, t_end, dt, fig_dt)
  
# Three trajectories: line, circle, ellipse
  # Line, circle and ellipse, with and without friction
  cases = {
      "[1,0,0,0]":    [1, 0, 0, 0],
      "[1,0,0,ω]":  [1, 0, 0, omega],
      "[1,0,0,ω/2]": [1, 0, 0, 0.5 * omega],
  }

  W = 5.4
  fig, axes = plt.subplots(1, 3, figsize=(W, 2.4))

  for ax, (name, V0_case) in zip(axes, cases.items()):
      gamma = 0.0
      t_list, V_list = ODE_RK4.runge_kutta_2nd_order_system(
          F, V0_case, t0, t_end, dt, fig_dt)
      ax.plot([v[0] for v in V_list], [v[2] for v in V_list],
              label=r"$\gamma=0$")

      gamma = 0.1
      t_list, V_list = ODE_RK4.runge_kutta_2nd_order_system(
          F, V0_case, t0, t_end, dt, fig_dt)
      ax.plot([v[0] for v in V_list], [v[2] for v in V_list],
              "--", label=rf"$\gamma={0.1}$")

      ax.plot(V0_case[0], V0_case[2], "go", label="Start")
      ax.set_title(name)
      ax.set_xlabel("x")
      ax.set_ylabel("y")
      ax.set_aspect("equal", adjustable="box")
      ax.set_xlim(-1.2, 1.2)
      ax.set_ylim(-1.2, 1.2)
      ax.set_xticks([-1, 0, 1])
      ax.set_yticks([-1, 0, 1])
      ax.grid(True, linewidth=0.5, alpha=0.4)

      ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=3,
          frameon=False, handlelength=1.2, columnspacing=0.8)
  
  plt.tight_layout(rect=[0, 0.1, 1, 1])
  plt.savefig("trajectories_friction.pdf", bbox_inches="tight")
  plt.show()


