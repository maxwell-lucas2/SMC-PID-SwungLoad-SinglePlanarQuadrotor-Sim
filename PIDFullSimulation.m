%% Planar Quadcopter with Tethered Mass - PID Control
%  Maxwell Lucas
%  Standardized for controller comparison
clear; close all; clc;

%% Parameters

dt    = 0.001;          % Simulation time step [s]
t_end = 25;             % Simulation end time [s]
t     = 0:dt:t_end;     % Time vector
N     = length(t);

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
quad.m     = 0.5;    % Mass [kg]
quad.J     = 0.01;   % Moment of inertia [kg*m^2]
quad.L     = 0.25;   % Arm length [m]
quad.g     = 9.81;   % Gravity [m/s^2]
quad.state = [0; 0; 2.5; 0; 0; 0]; % [x; dx; z; dz; theta; dtheta]

% Tethered mass 
mass.m     = 0.3;
mass.state = [0; 0; 1.5; 0];  % [x; dx; z; dz]

% Tether parameters 
tether.k  = 80;    % Spring constant [N/m]
tether.c  = 5.0;   % Damping coefficient [N*s/m]
tether.L0 = 1.0;   % Natural length [m]

%% PID gains
pid_alt = struct('Kp', 16.0, 'Ki', 1.5, 'Kd', 6.0, 'int', 0, 'int_max', 5);
pid_lat = struct('Kp',  2.5, 'Ki', 0.3, 'Kd', 3.5, 'int', 0, 'int_max', 2);
pid_att = struct('Kp', 25.0, 'Ki', 0.0, 'Kd', 8.0, 'int', 0, 'int_max', 10);

%% Pre-allocate logging vectors
log.x = zeros(N,1);
log.z = zeros(N,1);
log.dx = zeros(N,1);
log.dz = zeros(N,1);
log.theta = zeros(N,1);
log.dtheta = zeros(N,1);
log.x_mass  = zeros(N,1);
log.z_mass = zeros(N,1);
log.F1 = zeros(N,1);
log.F2 = zeros(N,1);
log.F_total = zeros(N,1);
log.tau  = zeros(N,1);
log.tether_length = zeros(N,1);
log.tether_force  = zeros(N,1);
log.e_z = zeros(N,1);
log.e_x  = zeros(N,1);
log.e_theta = zeros(N,1);
log.theta_cmd = zeros(N,1);

%% Main sim. loop
for i = 1:N

    % Unpack state
    x = quad.state(1);
    dx = quad.state(2);
    z = quad.state(3);
    dz = quad.state(4);
    theta = quad.state(5);
    dtheta = quad.state(6);

    % Waypoint management 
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
        n          = r / L;
        stretch    = L - tether.L0;
        v_rel      = hook_vel - mass_vel;
        v_rel_t    = dot(v_rel, n);
        F_tether   = tether.k * stretch + tether.c * v_rel_t;
        F_quad     = -F_tether * n;
        F_mass     =  F_tether * n;
    else
        F_quad = [0; 0];
        F_mass = [0; 0];
    end

    % Altitude PID
    e_z = z_des - z;
    pid_alt.int = max(-pid_alt.int_max, min(pid_alt.int_max, ...
                      pid_alt.int + e_z * dt));
    a_z_cmd = pid_alt.Kp * e_z + pid_alt.Ki * pid_alt.int ...
            - pid_alt.Kd * dz;
    % Tether feed-forward
    a_z_cmd = a_z_cmd - F_quad(2) / quad.m;

    % Lateral PID
    e_x = x_des - x;
    pid_lat.int = max(-pid_lat.int_max, min(pid_lat.int_max, ...
                      pid_lat.int + e_x * dt));
    a_x_cmd = pid_lat.Kp * e_x + pid_lat.Ki * pid_lat.int ...
            - pid_lat.Kd * dx;

    % Force mapping
    F_des_x   = quad.m * a_x_cmd;
    F_des_z   = quad.m * (a_z_cmd + quad.g);
    theta_cmd = atan2(-F_des_x, F_des_z);
    theta_cmd = max(-pi/4, min(pi/4, theta_cmd));
    F_total   = sqrt(F_des_x^2 + F_des_z^2);

    % Attitude PID
    e_theta = theta_cmd - theta;
    pid_att.int = max(-pid_att.int_max, min(pid_att.int_max, ...
                      pid_att.int + e_theta * dt));
    tau = pid_att.Kp * e_theta + pid_att.Ki * pid_att.int ...
        - pid_att.Kd * dtheta;

    % Motor mixing
    F1 = max(0, 0.5 * (F_total + tau / quad.L));
    F2 = max(0, 0.5 * (F_total - tau / quad.L));

    % Integrate
    quad.state = rk4_quad(quad, F1, F2, F_quad, dt);
    mass.state = rk4_mass(mass, F_mass, dt);

    % Logging
    log.x(i) = quad.state(1);
    log.z(i) = quad.state(3);
    log.dx(i)  = quad.state(2);
    log.dz(i) = quad.state(4);
    log.theta(i)  = quad.state(5);
    log.dtheta(i) = quad.state(6);
    log.x_mass(i) = mass.state(1);
    log.z_mass(i)  = mass.state(3);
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
end

%% PERFORMANCE METRICS
fprintf('\n===== PID CONTROLLER PERFORMANCE =====\n');

% Tracking RMSE
rmse_z = sqrt(mean((z_ref - log.z).^2));
rmse_x = sqrt(mean((x_ref - log.x).^2));
fprintf('Altitude RMSE:       %.4f m\n', rmse_z);
fprintf('Lateral  RMSE:       %.4f m\n', rmse_x);

% Steady-state error 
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

% Control effort
total_effort = trapz(t, log.F1 + log.F2);
fprintf('Total control effort (∫F dt):  %.2f N·s\n', total_effort);

% Control smoothness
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

% Settling time for first waypoint transition
first_wp_change = find(diff(z_ref) ~= 0, 1);
if ~isempty(first_wp_change)
    z_step    = z_ref(first_wp_change + 1) - z_ref(first_wp_change);
    threshold = 0.02 * abs(z_step);
    settled   = abs(z_ref - log.z) < threshold;
    % Find last crossing after step
    t_settle = NaN;
    for j = first_wp_change:N
        if all(settled(j:min(j+500,N)))
            t_settle = t(j) - t(first_wp_change);
            break;
        end
    end
    fprintf('First Z settling time (2%%): %.3f s\n', t_settle);
end

% Figure 1: Tracking Performance (main result)
figure('Position', [50 50 1400 900], 'Name', 'PID - Tracking Performance');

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

sgtitle('PID Controller - Tracking Performance', 'FontSize', 14, 'FontWeight', 'bold');

% Figure 2: Control Inputs
figure('Position', [100 100 1200 500], 'Name', 'PID - Control Inputs');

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

sgtitle('PID Controller - Control Inputs', 'FontSize', 14, 'FontWeight', 'bold');

% Figure 3: Tethered Mass + XZ Path
figure('Position', [150 150 1200 500], 'Name', 'PID - Payload & Path');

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

sgtitle('PID Controller - Payload & Trajectory', 'FontSize', 14, 'FontWeight', 'bold');

% Save metrics to workspace for later comparison
pid_metrics.rmse_z       = rmse_z;
pid_metrics.rmse_x       = rmse_x;
pid_metrics.ss_err_z     = ss_err_z;
pid_metrics.ss_err_x     = ss_err_x;
pid_metrics.max_err_z    = max_err_z;
pid_metrics.max_err_x    = max_err_x;
pid_metrics.total_effort = total_effort;
pid_metrics.thrust_TV    = thrust_TV;
pid_metrics.max_tether_F = max(log.tether_force);
pid_metrics.max_pitch    = max(abs(rad2deg(log.theta)));

save('pid_results.mat', 'log', 't', 'x_ref', 'z_ref', 'pid_metrics', ...
     'waypoints', 'quad', 'mass', 'tether');

fprintf('\nResults saved to pid_results.mat\n');

%% Helper functions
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
    ddx = Fx / quad.m;
    ddz = Fz / quad.m;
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
