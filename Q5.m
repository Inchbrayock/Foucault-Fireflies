%the characteristics of the pendulum
colat = 0.7181 ;
L = 3;
RE = 6378137;
omega = 2*pi/86400;
g = 9.81;
fric = -0.25*pi*0.09^2;
m = 28;
parameters=[colat,L,RE,omega,g,fric,m]


%the inital conditions of the pendulum
r0 = [1;0;1;0]
oscillations = 1000

oscills = (1:oscillations)
tspan = oscills * sqrt(L/g)*2*pi*10


options = odeset('reltol',1e-11,'abstol',1e-11);
[t, solution] = ode45(@(t,r) foucault(t, r, parameters), tspan, r0, options)



% the function takes a vector r of the form (x,vx,y,vy) and returns the
% derivative
function R = foucault(t,r,params)
R = zeros(4,1);
colat = params(1) ;
L = params(2);
RE = params(3);
omega = params(4);
g =  params(5);
fric =  params(6);
m =  params(7);   
x = r(1);
    vx = r(2);
    y = r(3);
    vy = r(4);
    z = -(L^2 - x^2 - y^2)^(1/2);
    vz = -(vx*x + vy*y)/z;
    R(1) = vx;
    R(3) = vy;
    Eqx = 2*omega*cos(colat)*vy + omega^2*RE*cos(colat)*sin(colat)-fric/m*vx^2;
    Eqy = -2*omega*sin(colat)*vz -2*omega*cos(colat)*vx -fric/m*vy^2;
    Eqz = 2*omega*sin(colat)*vy -g -fric/m*vz^2;
    R(2) = (1/(L^2+x^2+y^2))*(Eqx*(L^2+y^2-x^2)-2*Eqy*x*y-Eqz*x*z+(x/z^2)*((vx*y-vy*x)^2-L^2*(vx^2+vy^2)));
    R(4) = (1/(L^2+x^2+y^2))*(Eqy*(L^2+x^2-y^2)-2*Eqx*x*y-Eqz*y*z+(y/z^2)*((vx*y-vy*x)^2-L^2*(vx^2+vy^2)));
end

position = solution(:,[1,3])
