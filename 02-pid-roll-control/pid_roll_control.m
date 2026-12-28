%% Quadrotor Roll Control: PD and PID under Disturbance and Saturation
% Simulates the roll axis of a quadrotor, modelled as a double integrator.
% The script covers:
%   - Steady-state error of PD and PID under a constant disturbance torque
%   - Contribution of the P, I and D terms to the control torque
%   - Upper limit of the integral gain (Routh-Hurwitz criterion)
%   - Integral windup under torque saturation and anti-windup by clamping
%
% Requires: MATLAB R2020a or later, Control System Toolbox

clear; clc; close all;
s = tf('s');

% Output folder for the figures
if ~exist('figures', 'dir'), mkdir('figures'); end

%% Parameters
J  = 0.01;                  % moment of inertia [kg m^2]
Kp = 1;                     % proportional gain [Nm/rad]
Kd = 0.1;                   % derivative gain [Nm s/rad]
Ki = 2;                     % integral gain [Nm/(rad s)]
rad2degree = 180/pi;        % conversion factor for plots and printed results

%% Plant and Controllers
% Roll dynamics: J*phi_ddot = torque  ->  G(s) = 1/(J*s^2)
G    = 1/(J*s^2);
Cpd  = Kp + Kd*s;
Cpid = Kp + Kd*s + Ki/s;

%% Disturbance Response: PD vs PID
% Reference angle is zero. A constant 0.1 Nm disturbance torque acts
% against the control torque from t = 2 s onwards.
t = (0:0.001:8)';           % time vector [s]
d = 0.1*(t >= 2);           % disturbance torque [Nm]

% Transfer function from disturbance to error:
%   phi = G*(u - d),  e = -phi,  u = C*e   ->   e/d = G/(1 + C*G)
T_pd  = feedback(G, Cpd);
T_pid = feedback(G, Cpid);

e_pd  = lsim(T_pd,  d, t);  % PD error [rad]
e_pid = lsim(T_pid, d, t);  % PID error [rad]

figure('Position', [100 100 900 450]);
plot(t, e_pd*rad2degree, 'b', t, e_pid*rad2degree, 'r', 'LineWidth', 1.5);
grid on;
xlabel('Time [s]'); ylabel('Roll error [deg]');
title('PD vs PID under a constant 0.1 Nm disturbance');
legend('PD', 'PID', 'Location', 'east');
set(gca, 'FontSize', 12);
exportgraphics(gcf, 'figures/PD_vs_PID.png', 'Resolution', 300);

% Analytical steady-state error of PD: e = d/Kp
disp('--- Disturbance response ---');
disp(['PD  final error: ', num2str(e_pd(end)*rad2degree, '%.2f'),  ' deg (analytical: ', num2str(d(end)/Kp*rad2degree, '%.2f'), ' deg)']);
disp(['PID final error: ', num2str(abs(e_pid(end))*rad2degree, '%.2f'), ' deg']);

%% Torque Contribution of Each PID Term
% The integral and derivative are evaluated numerically from the error.
% At steady state the P and D torques vanish and the integral torque
% balances the disturbance.
torque_P = Kp*e_pid;                 % proportional torque [Nm]
torque_I = Ki*cumtrapz(t, e_pid);    % integral torque [Nm]
torque_D = Kd*gradient(e_pid, t);    % derivative torque [Nm]

figure('Position', [100 100 900 450]);
plot(t, torque_P, 'b', t, torque_I, 'r', t, d, 'k--', 'LineWidth', 1.5);
hold on;
plot(t, torque_D, 'Color', [0.15 0.6 0.15], 'LineWidth', 1.5);
grid on;
xlabel('Time [s]'); ylabel('Torque [Nm]');
title('Torque contribution of the P, I and D terms');
legend('P', 'I', 'Disturbance', 'D', 'Location', 'east');
set(gca, 'FontSize', 12);
exportgraphics(gcf, 'figures/torque_contribution.png', 'Resolution', 300);

disp('--- Final torques ---');
disp(['P: ', num2str(abs(torque_P(end)), '%.3f'), ' Nm,  I: ', num2str(torque_I(end), '%.3f'), ' Nm']);

%% Stability Limit of the Integral Gain
% Characteristic equation: J*s^3 + Kd*s^2 + Kp*s + Ki = 0
% Routh-Hurwitz condition for positive gains:
%   Kd*Kp > J*Ki   ->   Ki < Kd*Kp/J
Ki_max = Kd*Kp/J;
disp('--- Stability limit ---');
disp(['Routh-Hurwitz limit: Ki < ', num2str(Ki_max)]);

% Disturbance response for gains below and above the limit.
% The system is stable if all poles have negative real parts.
Ki_list = [2 5 9 11];
figure('Position', [100 100 1000 700]);
for n = 1:length(Ki_list)
    Ki_n = Ki_list(n);
    T_n  = feedback(G, Kp + Kd*s + Ki_n/s);
    e_n  = lsim(T_n, d, t);

    subplot(2, 2, n);
    plot(t, e_n*rad2degree, 'r', 'LineWidth', 1.2);
    grid on; ylim([-20 20]);
    xlabel('Time [s]'); ylabel('Error [deg]');

    p      = roots([J Kd Kp Ki_n]);  % closed-loop poles
    max_re = max(real(p));           % real part of the rightmost pole
    title(['Ki = ', num2str(Ki_n), '  (max Re = ', num2str(max_re, '%+.2f'), ')']);
    set(gca, 'FontSize', 12);
    disp(['Ki = ', num2str(Ki_n), ': maximum real part of the poles = ', num2str(max_re, '%.2f')]);
end
sgtitle(['Effect of Ki on stability (Routh-Hurwitz limit: Ki < ', num2str(Ki_max), ')']);
exportgraphics(gcf, 'figures/Ki_stability_limit.png', 'Resolution', 300);

%% Torque Saturation and Anti-Windup
% A 45 deg roll step is applied with the torque limited to 0.1 Nm and no
% disturbance. Two cases are compared:
%   Case 1: PID without anti-windup
%   Case 2: PID with clamping. Integration is paused while the torque is
%           saturated and the error would increase the saturation.
u_max = 0.1;                % torque limit [Nm]
ref   = 45*pi/180;          % reference angle [rad]

% Saturation is nonlinear, therefore the system is integrated numerically
% with a fixed time step (semi-implicit Euler) instead of lsim.
dt = 0.001;                 % time step [s]
t_sat = (0:dt:4)';
N  = length(t_sat);
angle_log    = zeros(N, 2); % roll angle, one column per case [rad]
integral_log = zeros(N, 2); % integral torque, one column per case [Nm]

for c = 1:2
    phi = 0; rate = 0; I = 0;               % initial conditions

    for k = 1:N
        angle_log(k, c)    = phi;
        integral_log(k, c) = I;

        % Control law. The derivative term uses the measured roll rate,
        % which avoids a derivative kick at the reference step.
        e     = ref - phi;
        u_cmd = Kp*e + I - Kd*rate;             % commanded torque
        u     = max(min(u_cmd, u_max), -u_max); % applied torque

        % Integral update with clamping (case 2 only)
        saturated = (u ~= u_cmd);
        same_sign = (u_cmd*e > 0);
        if ~(c == 2 && saturated && same_sign)
            I = I + Ki*e*dt;
        end

        % Roll dynamics: acceleration -> rate -> angle
        rate = rate + (u/J)*dt;
        phi  = phi + rate*dt;
    end
end

figure('Position', [100 100 1000 700]);
subplot(2, 1, 1);
plot(t_sat, angle_log(:,1)*rad2degree, 'r', t_sat, angle_log(:,2)*rad2degree, 'b', ...
     t_sat, ref*rad2degree*ones(N,1), 'k--', 'LineWidth', 1.5);
grid on; ylim([-150 150]);
xlabel('Time [s]'); ylabel('Roll angle [deg]');
title('45 deg step with a 0.1 Nm torque limit');
legend('No anti-windup', 'Anti-windup', 'Reference', 'Location', 'eastoutside');
set(gca, 'FontSize', 12);

subplot(2, 1, 2);
plot(t_sat, integral_log(:,1), 'r', t_sat, integral_log(:,2), 'b', ...
     t_sat, u_max*ones(N,1), 'k--', 'LineWidth', 1.5);
hold on;
plot(t_sat, -u_max*ones(N,1), 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
grid on;
xlabel('Time [s]'); ylabel('Integral torque [Nm]');
legend('No anti-windup', 'Anti-windup', 'Torque limit', 'Location', 'eastoutside');
set(gca, 'FontSize', 12);
exportgraphics(gcf, 'figures/anti_windup.png', 'Resolution', 300);

disp('--- Torque saturation ---');
disp(['Peak angle without anti-windup: ', num2str(max(angle_log(:,1))*rad2degree, '%.1f'), ' deg']);
disp(['Peak angle with anti-windup   : ', num2str(max(angle_log(:,2))*rad2degree, '%.1f'), ' deg']);
disp(['Final angle with anti-windup  : ', num2str(angle_log(end,2)*rad2degree, '%.1f'), ' deg']);
disp(['Max |integral torque|         : ', num2str(max(abs(integral_log(:,1))), '%.2f'), ' Nm without, ', num2str(max(abs(integral_log(:,2))), '%.2f'), ' Nm with anti-windup']);
