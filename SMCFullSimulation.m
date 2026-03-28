%% Planar Quadcopter with Tethered Mass - SMC Control
%  Maxwell Lucas
%  Standardized for controller comparison
clear; close all; clc;

%% parameters

dt = 0.001;          % Simulation time step [s]
t_end = 25;             % Simulation end time [s]
t = 0:dt:t_end;     % Time vector
N = length(t);

% Waypoint trajectory
waypoints = [0  2;
            -1  2;
             2  2;
             0  2;
             0  3;
             0  2];

wp_idx   = 1;
wp_tol   = 0.1;   % Distance tolerance [m]
wp_hold  = 0.4;   % Hold time at waypoint [s]
wp_timer = 0;
x_ref    = zeros(N,1);
z_ref    = zeros(N,1);

% Quadcopter parameters
quad.m     = 0.5; % Mass [kg]
quad.J     = 0.01; % Moment of inertia [kg*m^2]
quad.L     = 0.25; % Arm length [m]
quad.g     = 9.81; % Gravity [m/s^2]
quad.state = [0; 0; 2.5; 0; 0; 0]; % [x; dx; z; dz; theta; dtheta]

% Tethered mass (MATCHED: 0.3 kg for both controllers)
mass.m     = 0.3;
mass.state = [0; 0; 1.5; 0];  % [x; dx; z; dz]

% Tether parameters (identical for both controllers)
tether.k  = 80;    % Spring constant [N/m]
tether.c  = 5.0;   % Damping coefficient [N*s/m]
tether.L0 = 1.0;   % Natural length [m]

%% SMC Gains
smc_alt = struct('lambda', 6.0,  'eta', 5.0, 'phi', 0.5, 's_prev', 0);
smc_lat = struct('lambda', 3.5,  'eta', 2.5, 'phi', 0.8, 's_prev', 0);
smc_att = struct('lambda', 10.0, 'eta', 7.0, 'phi', 0.6, 's_prev', 0);

%% Pre-allocate logging variables
log.x = zeros(N,1);
log.z = zeros(N,1);
log.dx = zeros(N,1);
log.dz = zeros(N,1);
log.theta = zeros(N,1);
log.dtheta = zeros(N,1);
log.x_mass = zeros(N,1);
log.z_mass = zeros(N,1);
log.F1 = zeros(N,1);
log.F2 = zeros(N,1);
log.F_total = zeros(N,1);
log.tau = zeros(N,1);
log.tether_length = zeros(N,1);
log.tether_force = zeros(N,1);
log.e_z = zeros(N,1);
log.e_x = zeros(N,1);
log.e_theta = zeros(N,1);
log.theta_cmd = zeros(N,1);
log.s_alt = zeros(N,1);
log.s_lat = zeros(N,1);
log.s_att = zeros(N,1);

%% Mainsimulation Loop
for i = 1:N

    % Unpack state
    x = quad.state(1);
    dx = quad.state(2);
    z = quad.state(3);
    dz = quad.state(4);
    theta = quad.state(5);
    dtheta = quad.state(6);

    %  Waypoint management
    x_des = waypoints(wp_idx,1);
    z_des = waypoints(wp_idx,2);

    if hypot(x - x_des, z - z_des) < wp_tol
        wp_timer = wp_timer + dt;
    else
        wp_timer = 0;
    end
    if wp_timer >= wp_hold
        wp_idx   = min(wp_idx + 1, size(waypoints,1));
        wp_timer = 0;
    end

    x_ref(i) = x_des;
    z_ref(i) = z_des;

    % Tether physics
    hook_pos = [x; z];
    hook_vel = [dx; dz];
    mass_pos = [mass.state(1); mass.state(3)];
    mass_vel = [mass.state(2); mass.state(4)];

    r = hook_pos - mass_pos;
    L = norm(r);

    if L > tether.L0
        n  = r / L;
        stretch  = L - tether.L0;
        v_rel = hook_vel - mass_vel;
        v_rel_t = dot(v_rel, n);
        F_tether = tether.k * stretch + tether.c * v_rel_t;
        F_quad  = -F_tether * n;
        F_mass  =  F_tether * n;
    else
        F_quad = [0; 0];
        F_mass = [0; 0];
    end

    % Altitude SMC
    e_z     = z_des - z;
    e_dot_z = 0 - dz;
    [a_z_cmd, s_z, smc_alt] = smc_update(smc_alt, e_z, e_dot_z, 0);
    % Tether feed-forward
    a_z_cmd = a_z_cmd - F_quad(2) / quad.m;

    % Lateral SMC
    e_x     = x_des - x;
    e_dot_x = 0 - dx;
    [a_x_cmd, s_x, smc_lat] = smc_update(smc_lat, e_x, e_dot_x, 0);

    % Force mapping
    F_des_x   = quad.m * a_x_cmd;
    F_des_z   = quad.m * (a_z_cmd + quad.g);
    theta_cmd = atan2(-F_des_x, F_des_z);
    theta_cmd = max(-pi/4, min(pi/4, theta_cmd));
    F_total   = sqrt(F_des_x^2 + F_des_z^2);

    % Attitude SMC
    e_theta     = theta_cmd - theta;
    e_dot_theta = 0 - dtheta;
    [ddtheta_cmd, s_theta, smc_att] = smc_update(smc_att, e_theta, e_dot_theta, 0);
    tau = quad.J * ddtheta_cmd;

    % Motor mixing
    F1 = max(0, 0.5 * (F_total + tau / quad.L));
    F2 = max(0, 0.5 * (F_total - tau / quad.L));

    % Integrate
    quad.state = rk4_quad(quad, F1, F2, F_quad, dt);
    mass.state = rk4_mass(mass, F_mass, dt);

    % Log
    log.x(i) = quad.state(1);
    log.z(i) = quad.state(3);
    log.dx(i) = quad.state(2);
    log.dz(i) = quad.state(4);
    log.theta(i) = quad.state(5);
    log.dtheta(i) = quad.state(6);
    log.x_mass(i) = mass.state(1);
    log.z_mass(i) = mass.state(3);
    log.F1(i) = F1;
    log.F2(i) = F2;
    log.F_total(i) = F_total;
    log.tau(i) = tau;
    log.tether_length(i) = L;
    log.tether_force(i)  = norm(F_quad);
    log.e_z(i) = e_z;
    log.e_x(i) = e_x;
    log.e_theta(i) = e_theta;
    log.theta_cmd(i) = theta_cmd;
    log.s_alt(i) = s_z;
    log.s_lat(i) = s_x;
    log.s_att(i) = s_theta;
end

%% Performance Metrics
fprintf('\n===== SMC CONTROLLER PERFORMANCE =====\n');

% Tracking RMSE
rmse_z = sqrt(mean((z_ref - log.z).^2));
rmse_x = sqrt(mean((x_ref - log.x).^2));
fprintf('Altitude RMSE:       %.4f m\n', rmse_z);
fprintf('Lateral  RMSE:       %.4f m\n', rmse_x);

% Steady-state error (last 2 seconds)
ss_idx = t >= (t_end - 2);
ss_err_z = mean(abs(z_ref(ss_idx) - log.z(ss_idx)));
ss_err_x = mean(abs(x_ref(ss_idx) - log.x(ss_idx)));
fprintf('Altitude SS error:   %.4f m\n', ss_err_z);
fprintf('Lateral  SS error:   %.4f m\n', ss_err_x);

% Max absolute tracking error
max_err_z = max(abs(z_ref - log.z));
max_err_x = max(abs(x_ref - log.x));
fprintf('Max altitude error:  %.4f m\n', max_err_z);
fprintf('Max lateral  error:  %.4f m\n', max_err_x);

% Control effort (integral of total thrust)
total_effort = trapz(t, log.F1 + log.F2);
fprintf('Total control effort (∫F dt):  %.2f N·s\n', total_effort);

% Control smoothness (total variation of thrust)
dF1 = diff(log.F1);
dF2 = diff(log.F2);
thrust_TV = sum(abs(dF1)) + sum(abs(dF2));
fprintf('Thrust total variation:        %.2f N\n', thrust_TV);

% Tether statistics
fprintf('Max tether force:    %.2f N\n', max(log.tether_force));
fprintf('Mean tether force:   %.2f N\n', mean(log.tether_force));
fprintf('Std tether force:    %.2f N\n', std(log.tether_force));

% Max pitch angle
fprintf('Max |pitch|:         %.2f deg\n', max(abs(rad2deg(log.theta))));

% Sliding surface convergence
fprintf('Final sliding surfaces: s_z=%.4f, s_x=%.4f, s_θ=%.4f\n', ...
    log.s_alt(end), log.s_lat(end), log.s_att(end));

% Settling time for first waypoint transition
first_wp_change = find(diff(z_ref) ~= 0, 1);
if ~isempty(first_wp_change)
    z_step    = z_ref(first_wp_change + 1) - z_ref(first_wp_change);
    threshold = 0.02 * abs(z_step);
    settled   = abs(z_ref - log.z) < threshold;
    t_settle  = NaN;
    for j = first_wp_change:N
        if all(settled(j:min(j+500,N)))
            t_settle = t(j) - t(first_wp_change);
            break;
        end
    end
    fprintf('First Z settling time (2%%): %.3f s\n', t_settle);
end

%% Plots
% Tracking Performance
figure('Position', [50 50 1400 900], 'Name', 'SMC - Tracking Performance');

subplot(3,2,1);
plot(t, log.z, 'b-', 'LineWidth', 1.5); hold on;
plot(t, z_ref, 'r--', 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('Altitude [m]');
title('Altitude Tracking'); legend('Actual','Reference','Location','best');

subplot(3,2,2);
plot(t, log.x, 'b-', 'LineWidth', 1.5); hold on;
plot(t, x_ref, 'r--', 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('Position [m]');
title('Lateral Tracking'); legend('Actual','Reference','Location','best');

subplot(3,2,3);
plot(t, log.e_z, 'b-', 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('Error [m]');
title('Altitude Tracking Error'); yline(0,'k--');

subplot(3,2,4);
plot(t, log.e_x, 'b-', 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('Error [m]');
title('Lateral Tracking Error'); yline(0,'k--');

subplot(3,2,5);
plot(t, rad2deg(log.theta), 'b-', 'LineWidth', 1.2); hold on;
plot(t, rad2deg(log.theta_cmd), 'r--', 'LineWidth', 1.0);
grid on; xlabel('Time [s]'); ylabel('Angle [deg]');
title('Pitch Angle'); legend('\theta','\theta_{cmd}','Location','best');

subplot(3,2,6);
plot(t, log.tether_force, 'b-', 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('Force [N]');
title('Tether Force Magnitude');

sgtitle('SMC Controller - Tracking Performance', 'FontSize', 14, 'FontWeight', 'bold');

% Figure 2: Control Inputs
figure('Position', [100 100 1200 500], 'Name', 'SMC - Control Inputs');

subplot(1,3,1);
plot(t, log.F1, 'b-', t, log.F2, 'r-', 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('Thrust [N]');
title('Motor Thrusts'); legend('F_1','F_2');

subplot(1,3,2);
plot(t, log.F_total, 'b-', 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('Total Thrust [N]');
title('Total Thrust');

subplot(1,3,3);
plot(t, log.tau, 'b-', 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('Torque [N·m]');
title('Control Torque'); yline(0,'k--');

sgtitle('SMC Controller - Control Inputs', 'FontSize', 14, 'FontWeight', 'bold');

% Sliding Surfaces
figure('Position', [150 100 1200 400], 'Name', 'SMC - Sliding Surfaces');

subplot(1,3,1);
plot(t, log.s_alt, 'm-', 'LineWidth', 1.2);
yline(0, 'k--'); yline(smc_alt.phi, 'r:', 'LineWidth', 1);
yline(-smc_alt.phi, 'r:', 'LineWidth', 1);
grid on; xlabel('Time [s]'); ylabel('s_z');
title('Altitude Sliding Surface');
legend('s_z','','Boundary layer','Location','best');

subplot(1,3,2);
plot(t, log.s_lat, 'm-', 'LineWidth', 1.2);
yline(0, 'k--'); yline(smc_lat.phi, 'r:', 'LineWidth', 1);
yline(-smc_lat.phi, 'r:', 'LineWidth', 1);
grid on; xlabel('Time [s]'); ylabel('s_x');
title('Lateral Sliding Surface');

subplot(1,3,3);
plot(t, log.s_att, 'm-', 'LineWidth', 1.2);
yline(0, 'k--'); yline(smc_att.phi, 'r:', 'LineWidth', 1);
yline(-smc_att.phi, 'r:', 'LineWidth', 1);
grid on; xlabel('Time [s]'); ylabel('s_\theta');
title('Attitude Sliding Surface');

sgtitle('SMC Sliding Surface Convergence', 'FontSize', 14, 'FontWeight', 'bold');

% Payload & Path
figure('Position', [200 150 1200 500], 'Name', 'SMC - Payload & Path');

subplot(1,2,1);
plot(t, log.z_mass, 'b-', 'LineWidth', 1.2); hold on;
plot(t, log.z, 'b--', 'LineWidth', 0.8);
grid on; xlabel('Time [s]'); ylabel('Altitude [m]');
title('Payload vs Quad Altitude');
legend('Payload','Quad','Location','best');

subplot(1,2,2);
plot(log.x, log.z, 'b-', 'LineWidth', 1.5); hold on;
plot(waypoints(:,1), waypoints(:,2), 'r^', 'MarkerSize', 10, ...
     'MarkerFaceColor', 'r');
plot(log.x_mass, log.z_mass, 'b--', 'LineWidth', 0.8);
grid on; xlabel('X [m]'); ylabel('Z [m]'); axis equal;
title('Flight Path (XZ Plane)');
legend('Quad','Waypoints','Payload','Location','best');

sgtitle('SMC Controller - Payload & Trajectory', 'FontSize', 14, 'FontWeight', 'bold');

% Save metrics to workspace 
smc_metrics.rmse_z       = rmse_z;
smc_metrics.rmse_x       = rmse_x;
smc_metrics.ss_err_z     = ss_err_z;
smc_metrics.ss_err_x     = ss_err_x;
smc_metrics.max_err_z    = max_err_z;
smc_metrics.max_err_x    = max_err_x;
smc_metrics.total_effort = total_effort;
smc_metrics.thrust_TV    = thrust_TV;
smc_metrics.max_tether_F = max(log.tether_force);
smc_metrics.max_pitch    = max(abs(rad2deg(log.theta)));

save('smc_results.mat', 'log', 't', 'x_ref', 'z_ref', 'smc_metrics', ...
     'waypoints', 'quad', 'mass', 'tether', 'smc_alt', 'smc_lat', 'smc_att');

fprintf('\nResults saved to smc_results.mat\n');

%% Helper Functions
function [a_cmd, s, smc] = smc_update(smc, e, e_dot, dd_des)
    s    = e_dot + smc.lambda * e;
    a_eq = dd_des + smc.lambda * e_dot;
    if abs(s) <= smc.phi
        sat_s = s / smc.phi;       % Boundary layer (chattering reduction)
    else
        sat_s = sign(s);
    end
    a_sw  = smc.eta * sat_s;
    a_cmd = a_eq + a_sw;
    smc.s_prev = s;
end

function state_new = rk4_quad(quad, F1, F2, F_tether, dt)
    k1 = quad_dynamics(quad, quad.state, F1, F2, F_tether);
    k2 = quad_dynamics(quad, quad.state + 0.5*dt*k1, F1, F2, F_tether);
    k3 = quad_dynamics(quad, quad.state + 0.5*dt*k2, F1, F2, F_tether);
    k4 = quad_dynamics(quad, quad.state + dt*k3, F1, F2, F_tether);
    state_new = quad.state + (dt/6) * (k1 + 2*k2 + 2*k3 + k4);
end

function dstate = quad_dynamics(quad, state, F1, F2, F_tether)
    theta  = state(5);
    dtheta = state(6);
    F_thrust = F1 + F2;
    Fx = -F_thrust * sin(theta) + F_tether(1);
    Fz =  F_thrust * cos(theta) - quad.m * quad.g + F_tether(2);
    tau = (F1 - F2) * quad.L;
    ddx     = Fx / quad.m;
    ddz     = Fz / quad.m;
    ddtheta = tau / quad.J;
    dstate  = [state(2); ddx; state(4); ddz; dtheta; ddtheta];
end

function state_new = rk4_mass(mass, F_tether, dt)
    k1 = mass_dynamics(mass, mass.state, F_tether);
    k2 = mass_dynamics(mass, mass.state + 0.5*dt*k1, F_tether);
    k3 = mass_dynamics(mass, mass.state + 0.5*dt*k2, F_tether);
    k4 = mass_dynamics(mass, mass.state + dt*k3, F_tether);
    state_new = mass.state + (dt/6) * (k1 + 2*k2 + 2*k3 + k4);
end

function dstate = mass_dynamics(mass, state, F_tether)
    Fx = F_tether(1);
    Fz = F_tether(2) - mass.m * 9.81;
    ddx = Fx / mass.m;
    ddz = Fz / mass.m;
    dstate = [state(2); ddx; state(4); ddz];
end
