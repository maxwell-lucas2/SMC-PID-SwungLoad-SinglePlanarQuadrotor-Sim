%% PID vs SMC Controller Comparison
%  Maxwell Lucas
%  Run AFTER both PIDFullSimulation.m and SMCFullSimulation.m
%  Loads pid_results.mat and smc_results.mat
clear; close all; clc;

%% ======================== LOAD RESULTS ==================================
pid = load('pid_results.mat');
smc = load('smc_results.mat');

t  = pid.t;
N  = length(t);

% Verify parameter match
assert(pid.quad.m == smc.quad.m, 'Quad mass mismatch!');
assert(pid.mass.m == smc.mass.m, 'Payload mass mismatch!');
assert(pid.tether.k == smc.tether.k, 'Tether stiffness mismatch!');
fprintf('Parameter check passed: m_q=%.2f kg, m_p=%.2f kg, k=%.0f N/m\n', ...
    pid.quad.m, pid.mass.m, pid.tether.k);

%% ======================== FIGURE 1: TRACKING OVERLAY ====================
figure('Position', [50 50 1400 900], 'Name', 'Tracking Comparison');

% Altitude tracking
subplot(3,2,1);
plot(t, pid.log.z, 'b-', 'LineWidth', 1.5); hold on;
plot(t, smc.log.z, 'Color', [0.85 0.33 0.1], 'LineWidth', 1.5);
plot(t, pid.z_ref, 'y--', 'LineWidth', 1.0);
grid on; xlabel('Time [s]'); ylabel('Altitude [m]');
title('Altitude Tracking');
legend('PID', 'SMC', 'Reference', 'Location', 'best');

% Lateral tracking
subplot(3,2,2);
plot(t, pid.log.x, 'b-', 'LineWidth', 1.5); hold on;
plot(t, smc.log.x, 'Color', [0.85 0.33 0.1], 'LineWidth', 1.5);
plot(t, pid.x_ref, 'y--', 'LineWidth', 1.0);
grid on; xlabel('Time [s]'); ylabel('Position [m]');
title('Lateral Tracking');
legend('PID', 'SMC', 'Reference', 'Location', 'best');

% Altitude error
subplot(3,2,3);
plot(t, pid.log.e_z, 'b-', 'LineWidth', 1.2); hold on;
plot(t, smc.log.e_z, 'Color', [0.85 0.33 0.1], 'LineWidth', 1.2);
yline(0, 'y--');
grid on; xlabel('Time [s]'); ylabel('Error [m]');
title('Altitude Tracking Error');
legend('PID', 'SMC', 'Location', 'best');

% Lateral error
subplot(3,2,4);
plot(t, pid.log.e_x, 'b-', 'LineWidth', 1.2); hold on;
plot(t, smc.log.e_x, 'Color', [0.85 0.33 0.1], 'LineWidth', 1.2);
yline(0, 'y--');
grid on; xlabel('Time [s]'); ylabel('Error [m]');
title('Lateral Tracking Error');
legend('PID', 'SMC', 'Location', 'best');

% Pitch angle
subplot(3,2,5);
plot(t, rad2deg(pid.log.theta), 'b-', 'LineWidth', 1.2); hold on;
plot(t, rad2deg(smc.log.theta), 'Color', [0.85 0.33 0.1], 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('Pitch [deg]');
title('Pitch Angle');
legend('PID', 'SMC', 'Location', 'best');

% Tether force
subplot(3,2,6);
plot(t, pid.log.tether_force, 'b-', 'LineWidth', 1.2); hold on;
plot(t, smc.log.tether_force, 'Color', [0.85 0.33 0.1], 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('Force [N]');
title('Tether Force');
legend('PID', 'SMC', 'Location', 'best');

sgtitle('PID vs SMC - Tracking Performance Comparison', ...
    'FontSize', 14, 'FontWeight', 'bold');

%% ======================== FIGURE 2: CONTROL EFFORT ======================
figure('Position', [100 100 1400 500], 'Name', 'Control Effort Comparison');

subplot(1,3,1);
plot(t, pid.log.F1 + pid.log.F2, 'b-', 'LineWidth', 1.0); hold on;
plot(t, smc.log.F1 + smc.log.F2, 'Color', [0.85 0.33 0.1], 'LineWidth', 1.0);
grid on; xlabel('Time [s]'); ylabel('Total Thrust [N]');
title('Total Thrust');
legend('PID', 'SMC', 'Location', 'best');

subplot(1,3,2);
plot(t, pid.log.tau, 'b-', 'LineWidth', 1.0); hold on;
plot(t, smc.log.tau, 'Color', [0.85 0.33 0.1], 'LineWidth', 1.0);
yline(0, 'y--');
grid on; xlabel('Time [s]'); ylabel('Torque [N·m]');
title('Control Torque');
legend('PID', 'SMC', 'Location', 'best');

subplot(1,3,3);
% Cumulative control effort over time
pid_cum_effort = cumtrapz(t, pid.log.F1 + pid.log.F2);
smc_cum_effort = cumtrapz(t, smc.log.F1 + smc.log.F2);
plot(t, pid_cum_effort, 'b-', 'LineWidth', 1.5); hold on;
plot(t, smc_cum_effort, 'Color', [0.85 0.33 0.1], 'LineWidth', 1.5);
grid on; xlabel('Time [s]'); ylabel('Cumulative Effort [N·s]');
title('Cumulative Control Effort');
legend('PID', 'SMC', 'Location', 'best');

sgtitle('PID vs SMC - Control Effort Comparison', ...
    'FontSize', 14, 'FontWeight', 'bold');

%% ======================== FIGURE 3: XZ PATH OVERLAY =====================
figure('Position', [150 150 700 600], 'Name', 'Flight Path Comparison');

plot(pid.log.x, pid.log.z, 'b-', 'LineWidth', 1.8); hold on;
plot(smc.log.x, smc.log.z, 'Color', [0.85 0.33 0.1], 'LineWidth', 1.8);
plot(pid.waypoints(:,1), pid.waypoints(:,2), 'k^', 'MarkerSize', 12, ...
     'MarkerFaceColor', [0.3 0.3 0.3]);
% Payload paths
plot(pid.log.x_mass, pid.log.z_mass, 'b--', 'LineWidth', 0.8);
plot(smc.log.x_mass, smc.log.z_mass, '--', 'Color', [0.85 0.33 0.1], 'LineWidth', 0.8);

grid on; axis equal; xlabel('X [m]'); ylabel('Z [m]');
title('Flight Path Comparison (XZ Plane)', 'FontSize', 13);
legend('PID Quad', 'SMC Quad', 'Waypoints', 'PID Payload', 'SMC Payload', ...
       'Location', 'best');

%% ======================== FIGURE 4: PAYLOAD COMPARISON ==================
figure('Position', [200 200 1200 400], 'Name', 'Payload Comparison');

subplot(1,2,1);
plot(t, pid.log.z_mass, 'b-', 'LineWidth', 1.2); hold on;
plot(t, smc.log.z_mass, 'Color', [0.85 0.33 0.1], 'LineWidth', 1.2);
grid on; xlabel('Time [s]'); ylabel('Altitude [m]');
title('Payload Altitude');
legend('PID', 'SMC', 'Location', 'best');

subplot(1,2,2);
plot(t, pid.log.tether_length, 'b-', 'LineWidth', 1.2); hold on;
plot(t, smc.log.tether_length, 'Color', [0.85 0.33 0.1], 'LineWidth', 1.2);
yline(pid.tether.L0, 'y--', 'LineWidth', 1);
grid on; xlabel('Time [s]'); ylabel('Length [m]');
title('Tether Length');
legend('PID', 'SMC', 'Natural Length', 'Location', 'best');

sgtitle('PID vs SMC - Payload Dynamics', 'FontSize', 14, 'FontWeight', 'bold');

%% ======================== METRICS COMPARISON TABLE =======================
pm = pid.pid_metrics;
sm = smc.smc_metrics;

fprintf('\n');
fprintf('=================================================================\n');
fprintf('          PID vs SMC  -  PERFORMANCE COMPARISON TABLE\n');
fprintf('=================================================================\n');
fprintf('%-30s | %12s | %12s\n', 'Metric', 'PID', 'SMC');
fprintf('%s\n', repmat('-', 1, 60));
fprintf('%-30s | %12.4f | %12.4f\n', 'Altitude RMSE [m]',       pm.rmse_z,       sm.rmse_z);
fprintf('%-30s | %12.4f | %12.4f\n', 'Lateral  RMSE [m]',       pm.rmse_x,       sm.rmse_x);
fprintf('%-30s | %12.4f | %12.4f\n', 'Altitude SS Error [m]',   pm.ss_err_z,     sm.ss_err_z);
fprintf('%-30s | %12.4f | %12.4f\n', 'Lateral  SS Error [m]',   pm.ss_err_x,     sm.ss_err_x);
fprintf('%-30s | %12.4f | %12.4f\n', 'Max Altitude Error [m]',  pm.max_err_z,    sm.max_err_z);
fprintf('%-30s | %12.4f | %12.4f\n', 'Max Lateral  Error [m]',  pm.max_err_x,    sm.max_err_x);
fprintf('%-30s | %12.2f | %12.2f\n', 'Total Ctrl Effort [N·s]', pm.total_effort, sm.total_effort);
fprintf('%-30s | %12.2f | %12.2f\n', 'Thrust Total Variation',   pm.thrust_TV,    sm.thrust_TV);
fprintf('%-30s | %12.2f | %12.2f\n', 'Max Tether Force [N]',    pm.max_tether_F, sm.max_tether_F);
fprintf('%-30s | %12.2f | %12.2f\n', 'Max |Pitch| [deg]',       pm.max_pitch,    sm.max_pitch);
fprintf('=================================================================\n');
fprintf('\nSimulation parameters: m_quad=%.2f kg, m_payload=%.2f kg\n', ...
    pid.quad.m, pid.mass.m);
fprintf('Tether: k=%.0f N/m, c=%.1f N·s/m, L0=%.1f m\n', ...
    pid.tether.k, pid.tether.c, pid.tether.L0);
fprintf('Time step: dt=%.4f s, Duration: %.0f s\n', t(2)-t(1), t(end));
