colat = 0.7181
L = 67;
RE = 6378137;
omega = 2*pi/86400;
g = 9.81;
fric = 0.25*pi*0.09^2; %0.25*pi*0.09^2
m = 28;
parameters = [colat,L,RE,omega,g,fric,m];


EQx =  omega^2*RE*cos(colat)*sin(colat);


% The inital conditions of the pendulum
r0 = [3+EQx;0;0;0];


%swing period of the pendulum
maxangle = asin(r0(1)/L);
swingperiod = sqrt(L/g)*2*pi*(1+maxangle^2/16+11*maxangle^4/3072+173*maxangle^6/737280);


%number of oscillations 
oscillations = 3000;

% solving the equations
tspan = (0:oscillations)*swingperiod;
options = odeset('reltol',1e-11,'abstol',1e-11);
[t, solution] = ode113(@(t,r) foucault(t, r, parameters), tspan, r0, options);
position = solution(:,[1,3]);



%plotting the graph
tspanhrs = tspan/3600
ampl = vecnorm(position-[EQx,0],2,2);
hold on
plot(tspanhrs, ampl)
ylabel('amplitude');
xlabel('$t$ (hours)','interpreter','latex');

% The function takes a vector r of the form (x,vx,y,vy) and returns the derivative
function R = foucault(~, r, params)
R = zeros(4,1);
colat = params(1);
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
Eqx = 2*omega*cos(colat)*vy + omega^2*RE*cos(colat)*sin(colat) - fric/m*vx;
Eqy = -2*omega*sin(colat)*vz - 2*omega*cos(colat)*vx - fric/m*vy;
Eqz = 2*omega*sin(colat)*vy - g - fric/m*vz;
R(2) = (1/L^2)*(Eqx*(L^2-x^2)-Eqy*x*y-Eqz*x*z+(x/z^2)*((vx*y-vy*x)^2-L^2*(vx^2+vy^2)));
R(4) = (1/L^2)*(Eqy*(L^2-y^2)-Eqx*x*y-Eqz*y*z+(y/z^2)*((vx*y-vy*x)^2-L^2*(vx^2+vy^2)));
end
