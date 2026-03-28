%% SMC Quadcopter-Tether Simulation - Step Size Convergence Study
%  Maxwell Lucas
%  Standardized for controller comparison
clear; clc; close all;

%% ======================== SWEEP CONFIGURATION ===========================
% BOTH controllers use the same dt values for a fair comparison
dt_list = [0.0001, 0.0005, 0.001, 0.005, 0.01, 0.02];

% Shared test trajectory
waypoints = [0 0;
             3 3];
t_end = 15;     % Same duration for both sweeps

%% ======================== RUN SWEEP =====================================
colors = lines(length(dt_list));
results = struct();

figure('Position', [50 50 1400 600], 'Name', 'SMC Step Size Sweep');

% --- Subplot 1: XZ paths ---
subplot(1,2,1); hold on; grid on;
title('SMC Flight Path vs. Step Size');
xlabel('X [m]'); ylabel('Z [m]'); axis equal;

for k = 1:length(dt_list)
    dt = dt_list(k);
    fprintf('SMC dt = %.4f ... ', dt);

    [x_path, z_path, rmse_z, rmse_x, effort] = run_smc_sim(dt, waypoints, t_end);

    results(k).dt     = dt;
    results(k).x      = x_path;
    results(k).z      = z_path;
    results(k).rmse_z = rmse_z;
    results(k).rmse_x = rmse_x;
    results(k).effort = effort;

    plot(x_path, z_path, 'LineWidth', 2, 'Color', colors(k,:));
    fprintf('RMSE_z=%.4f  RMSE_x=%.4f\n', rmse_z, rmse_x);
end

legend(arrayfun(@(d) sprintf('dt = %.4f', d), dt_list, 'UniformOutput', false), ...
       'Location','best');
plot(waypoints(:,1), waypoints(:,2), 'r^', 'MarkerSize', 12, ...
     'MarkerFaceColor', 'r', 'HandleVisibility','off');

% --- Subplot 2: RMSE vs dt (convergence plot) ---
subplot(1,2,2); hold on; grid on;
dt_vals   = [results.dt];
rmse_z_vals = [results.rmse_z];
rmse_x_vals = [results.rmse_x];

plot(dt_vals, rmse_z_vals, 'bo-', 'LineWidth', 2, 'MarkerFaceColor', 'b');
plot(dt_vals, rmse_x_vals, 'rs-', 'LineWidth', 2, 'MarkerFaceColor', 'r');
set(gca, 'XScale', 'log');
xlabel('Step Size dt [s]'); ylabel('RMSE [m]');
title('SMC Tracking RMSE vs. Step Size');
legend('Altitude RMSE', 'Lateral RMSE', 'Location', 'best');

sgtitle('SMC Controller - Step Size Convergence', 'FontSize', 14, 'FontWeight', 'bold');

% Print summary table
fprintf('\n===== SMC STEP SIZE CONVERGENCE TABLE =====\n');
fprintf('%-10s | %-12s | %-12s | %-12s\n', 'dt [s]', 'RMSE_z [m]', 'RMSE_x [m]', 'Effort [N·s]');
fprintf('%s\n', repmat('-', 1, 52));
for k = 1:length(dt_list)
    fprintf('%-10.4f | %-12.4f | %-12.4f | %-12.2f\n', ...
        results(k).dt, results(k).rmse_z, results(k).rmse_x, results(k).effort);
end

save('smc_stepsize_results.mat', 'results', 'dt_list');
fprintf('\nResults saved to smc_stepsize_results.mat\n');

%% ======================== SIMULATION FUNCTION ===========================
function [x_traj, z_traj, rmse_z, rmse_x, effort] = run_smc_sim(dt, waypoints, t_end)

    t = 0:dt:t_end;
    N = length(t);

    % Quadcopter (identical to full sim)
    quad.m = 0.5; quad.J = 0.01; quad.L = 0.25; quad.g = 9.81;
    quad.state = [0; 0; 0; 0; 0; 0];

    % Tethered mass (MATCHED)
    mass.m = 0.3;
    mass.state = [0; 0; -1; 0];

    % Tether
    tether.k = 80; tether.c = 5.0; tether.L0 = 1.0;

    % SMC gains (identical to full sim)
    smc_alt = struct('lambda', 6.0, 'eta', 5.0, 'phi', 0.5, 's_prev', 0);
    smc_lat = struct('lambda', 3.5, 'eta', 2.5, 'phi', 0.8, 's_prev', 0);
    smc_att = struct('lambda', 10.0, 'eta', 7.0, 'phi', 0.6, 's_prev', 0);

    wp_idx = 1; wp_tol = 0.1; wp_hold = 0.4; wp_timer = 0;

    x_traj = zeros(N,1);
    z_traj = zeros(N,1);
    x_ref  = zeros(N,1);
    z_ref  = zeros(N,1);
    F_log  = zeros(N,1);

    for i = 1:N
        x = quad.state(1); dx = quad.state(2);
        z = quad.state(3); dz = quad.state(4);
        theta = quad.state(5); dtheta = quad.state(6);

        x_des = waypoints(wp_idx,1);
        z_des = waypoints(wp_idx,2);

        if hypot(x-x_des, z-z_des) < wp_tol
            wp_timer = wp_timer + dt;
        else
            wp_timer = 0;
        end
        if wp_timer >= wp_hold
            wp_idx = min(wp_idx+1, size(waypoints,1));
            wp_timer = 0;
        end

        x_traj(i) = x; z_traj(i) = z;
        x_ref(i) = x_des; z_ref(i) = z_des;

        % Tether
        hook_pos = [x; z]; hook_vel = [dx; dz];
        mass_pos = [mass.state(1); mass.state(3)];
        mass_vel = [mass.state(2); mass.state(4)];
        r = hook_pos - mass_pos; L = norm(r);

        if L > tether.L0
            n = r/L; stretch = L - tether.L0;
            v_rel = hook_vel - mass_vel; v_rel_t = dot(v_rel, n);
            F_t = tether.k*stretch + tether.c*v_rel_t;
            F_quad = -F_t*n; F_mass = F_t*n;
        else
            F_quad = [0;0]; F_mass = [0;0];
        end

        % Altitude SMC
        e_z = z_des - z; e_dot_z = -dz;
        [a_z_cmd, ~, smc_alt] = smc_update(smc_alt, e_z, e_dot_z, 0);
        a_z_cmd = a_z_cmd - F_quad(2)/quad.m;  % tether feed-forward

        % Lateral SMC
        e_x = x_des - x; e_dot_x = -dx;
        [a_x_cmd, ~, smc_lat] = smc_update(smc_lat, e_x, e_dot_x, 0);

        % Force mapping
        F_des_x = quad.m*a_x_cmd;
        F_des_z = quad.m*(a_z_cmd + quad.g);
        theta_cmd = max(-pi/4, min(pi/4, atan2(-F_des_x, F_des_z)));
        F_total = sqrt(F_des_x^2 + F_des_z^2);

        % Attitude SMC
        e_theta = theta_cmd - theta; e_dot_theta = -dtheta;
        [ddtheta_cmd, ~, smc_att] = smc_update(smc_att, e_theta, e_dot_theta, 0);
        tau = quad.J * ddtheta_cmd;

        % Motor mixing
        F1 = max(0, 0.5*(F_total + tau/quad.L));
        F2 = max(0, 0.5*(F_total - tau/quad.L));
        F_log(i) = F1 + F2;

        % Integrate
        quad.state = rk4_quad(quad, F1, F2, F_quad, dt);
        mass.state = rk4_mass(mass, F_mass, dt);
    end

    rmse_z = sqrt(mean((z_ref - z_traj).^2));
    rmse_x = sqrt(mean((x_ref - x_traj).^2));
    effort = trapz(t, F_log);
end

%% ======================== HELPER FUNCTIONS ==============================
function [a_cmd, s, smc] = smc_update(smc, e, e_dot, dd_des)
    s = e_dot + smc.lambda * e;
    a_eq = dd_des + smc.lambda * e_dot;
    if abs(s) <= smc.phi
        sat_s = s / smc.phi;
    else
        sat_s = sign(s);
    end
    a_cmd = a_eq + smc.eta * sat_s;
    smc.s_prev = s;
end

function state_new = rk4_quad(quad, F1, F2, Ft, dt)
    k1 = qdyn(quad, quad.state, F1, F2, Ft);
    k2 = qdyn(quad, quad.state+0.5*dt*k1, F1, F2, Ft);
    k3 = qdyn(quad, quad.state+0.5*dt*k2, F1, F2, Ft);
    k4 = qdyn(quad, quad.state+dt*k3, F1, F2, Ft);
    state_new = quad.state + (dt/6)*(k1+2*k2+2*k3+k4);
end

function ds = qdyn(q, s, F1, F2, Ft)
    th = s(5); F = F1+F2;
    Fx = -F*sin(th)+Ft(1); Fz = F*cos(th)-q.m*q.g+Ft(2);
    ds = [s(2); Fx/q.m; s(4); Fz/q.m; s(6); (F1-F2)*q.L/q.J];
end

function state_new = rk4_mass(mass, Ft, dt)
    k1 = mdyn(mass, mass.state, Ft);
    k2 = mdyn(mass, mass.state+0.5*dt*k1, Ft);
    k3 = mdyn(mass, mass.state+0.5*dt*k2, Ft);
    k4 = mdyn(mass, mass.state+dt*k3, Ft);
    state_new = mass.state + (dt/6)*(k1+2*k2+2*k3+k4);
end

function ds = mdyn(m, s, Ft)
    ds = [s(2); Ft(1)/m.m; s(4); (Ft(2)-m.m*9.81)/m.m];
end
