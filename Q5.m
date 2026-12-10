% Co-latitudes for Paris, North Pole, Mexico City, and Equator (rad)
colats = [0.7181, 0, 1.2316, pi/2];

% The characteristics of the pendulum
L = 67;
RE = 6378137;
omega = 2*pi/86400;
g = 9.81;
fric = 0;
m = 28;
oscillations = 25000;
tspan = [0, oscillations*sqrt(L/g)*2*pi];
options = odeset('reltol', 1e-11, 'abstol', 1e-11);

for i = 1:length(colats)
    colat = colats(i);
    parameters = [colat, L, RE, omega, g, fric, m];
    % Equilibrium position due to centrifugal force
    x_eq = (L*omega^2*RE*cos(colat)*sin(colat))/g;

    % The initial conditions of the pendulum
    r0 = [3 + x_eq; 0; 0; 0];
    [t, solution] = ode113(@(t, r) foucault(t, r, parameters), tspan, r0, options);

    % Shift x to the true equilibrium position before finding peaks
    x_centered = solution(:, 1) - x_eq;
    y = solution(:, 3);

    % Turning points
    dist = sqrt(x_centered.^2 + y.^2);
    [~, loc] = findpeaks(dist);

    % Compute precession angle
    angles = mod(atan2(y(loc), x_centered(loc)), pi);
    angles(angles > pi/2) = angles(angles > pi/2) - pi;
    pr_num = unwrap(2*angles)/2;
    t_pks = t(loc);
    t_hours = t_pks/3600;

    % Plot comparison in hours and degrees
    if i == 1
        pr_theory = -omega*cos(colat)*t_pks;
        figure;
        plot(t_hours, rad2deg(pr_num), Color = '#1f77b4', LineWidth = 5); hold on;
        plot(t_hours, rad2deg(pr_theory), '--', Color = '#ff7f0e', LineWidth = 5);
        xlabel('Time (hours)');
        ylabel('Precession Angle (degrees)');
        legend('Numerical (Eq. 4)', 'Analytical Prediction');
        xlim([0, 100]);
        set(gca, FontSize = 20);
        grid on;

        % Plot precession for all locations
        figure;
        plot(t_hours, ones(length(t_pks), 1)*(-360), '--', Color = '#1f77b4', LineWidth = 4); hold on;
    end

    plot(t_hours, rad2deg(pr_num), LineWidth = 4);
end
xlim([0, 100]);
xlabel('Time (hours)');
set(gca, FontSize = 20);
ylabel('Precession Angle (degrees)');
legend('One full revolution', 'Paris', 'North Pole', 'Mexico City', 'Equator', Location = 'southwest');
grid on;

% The function takes a vector r of the form (x, vx, y, vy) and returns the derivative
function R = foucault(~, r, params)
    R = zeros(4, 1);
    colat = params(1);
    L = params(2);
    RE = params(3);
    omega = params(4);
    g = params(5);
    fric = params(6);
    m = params(7);
    x = r(1);
    vx = r(2);
    y = r(3);
    vy = r(4);
    z = -(L^2 - x^2 - y^2)^(1/2);
    vz = -(vx*x + vy*y)/z;
    R(1) = vx;
    R(3) = vy;
    Eqx = 2*omega*cos(colat)*vy + omega^2*RE*cos(colat)*sin(colat) - fric/m*abs(vx)*vx;
    Eqy = -2*omega*sin(colat)*vz - 2*omega*cos(colat)*vx - fric/m*abs(vy)*vy;
    Eqz = 2*omega*sin(colat)*vy - g - fric/m*abs(vz)*vz;
    R(2) = (1/(L^2))*(Eqx*(L^2 - x^2) - Eqy*x*y - Eqz*x*z + (x/z^2)*((vx*y - vy*x)^2 - L^2*(vx^2 + vy^2)));
    R(4) = (1/(L^2))*(Eqy*(L^2 - y^2) - Eqx*x*y - Eqz*y*z + (y/z^2)*((vx*y - vy*x)^2 - L^2*(vx^2 + vy^2)));
end
