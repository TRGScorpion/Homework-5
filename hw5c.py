# region imports
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
# endregion

# region functions
def ode_system(t, X, *params):
    '''
    The ode system is defined in terms of state variables.
    I have as unknowns:
    x: position of the piston (This is not strictly needed unless I want to know x(t))
    xdot: velocity of the piston
    p1: pressure on right of piston
    p2: pressure on left of the piston
    For initial conditions, we see: x=x0=0, xdot=0, p1=p1_0=p_a, p2=p2_0=p_a
    :param X: The list of state variables.
    :param t: The time for this instance of the function.
    :param params: the list of physical constants for the system.
    :return: The list of derivatives of the state variables.
    '''
    #unpack the parameters
    A, Cd, ps, pa, V, beta, rho, Kvalve, m, y=params

    #state variables
    #x = X[0]
    #xdot = X[1]
    #p1 = X[2]
    #p2 = X[3]

    #calculate derivitives
    #conveniently rename the state variables
    x = X[0]
    xdot = X[1]
    p1 = X[2]
    p2 = X[3]
    Q1 = Kvalve * y * np.sqrt(abs(ps - p1)) * np.sign(ps - p1) #gets the flow for section one. np.sqrt(abs()) * np.sign() ensures no complex numbers, and that the sign remains
    Q2 = Kvalve * y * np.sqrt(abs(p2 - pa)) * np.sign(p2 - pa) #gets the flow for section two.
    V1 = V + A * x #volume of section one
    V2 = V - A * x #volume of section two

    #use my equations from the assignment
    xddot = (p1-p2)*A/m #acceleration
    p1dot = (Q1-A*xdot) * (beta/V1) #pressure change in section one
    p2dot = (-Q2+A*xdot) * (beta/V2) #pressure change in section two

    #return the list of derivatives of the state variables
    return [xdot, xddot, p1dot, p2dot]

def main():
    #After some trial and error, I found all the action seems to happen in the first 0.02 seconds
    tspan = (0,0.02) #needed for solve_ivp for the time span
    teval=np.linspace(0,0.02,200) #even spacing for the time span
    #myargs=(A, Cd, Ps, Pa, V, beta, rho, Kvalve, m, y)
    myargs=(4.909E-4, 0.6, 1.4E7,1.0E5,1.473E-4,2.0E9,850.0,2.0E-5,30, 0.002)
    #because the solution calls for x, xdot, p1 and p2, I make these the state variables X[0], X[1], X[2], X[3]
    #ic=[x=0, xdot=0, p1=pa, p2=pa]
    pa = myargs[3]
    ic = [0,0,pa,pa]
    #call odeint with ode_system as callback
    sln=solve_ivp(lambda t, X: ode_system(t, X, *myargs), tspan, ic, t_eval=teval, method='RK45')

    #unpack result into meaningful names
    xvals=sln.y[0]
    xdot=sln.y[1]
    p1=sln.y[2]
    p2=sln.y[3]
    t = sln.t

    #plot the result
    plt.subplot(2, 1, 1) #this had a useless copy
    plt.plot(t, xvals*1000, 'r-', label='$x$') #graph the position, but converting m to mm
    plt.ylabel('Position (mm)')
    plt.legend(loc='upper left')
    plt.grid(True) #I like gridlines

    ax2=plt.twinx()
    ax2.plot(t, xdot, 'b-', label='$\dot{x}$') #graphs the velocity
    plt.ylabel('Velocity (m/s)')
    plt.legend(loc='lower right')

    plt.subplot(2,1,2)
    plt.plot(t, p1/1e6, 'b-', label='$P_1$') #graph pressure one, but converts Pa to MPa
    plt.plot(t, p2/1e6, 'r-', label='$P_2$') #graph pressure two, but converts Pa to MPa
    plt.legend(loc='lower right')
    plt.xlabel('Time (s)')
    plt.ylabel('Pressure (MPa)')
    plt.grid(True)

    plt.show()
# endregion

# region function calls
if __name__=="__main__":
    main()
# endregion