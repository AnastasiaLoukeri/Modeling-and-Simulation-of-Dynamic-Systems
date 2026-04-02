

clear; clc; close all;
set(groot, 'defaultFigureColor', 'w');
%% Requirement 1 - State Space Equations

% Parameters in a specific range
m = 0.9;    % [kg]   m ∈ [0.75, 1]
k = 12.0;   % [N/m]  k ∈ [10, 15]
c = 0.25;   % [N·s/m] c ∈ [0.15, 0.35]

fprintf('Requirement 1\n');
fprintf('Parameters: m=%.2f kg, k=%.2f N/m, c=%.2f N·s/m\n', m, k, c);

%  x1 = x, x2 = x_dot 
% x_dot = A*x + B*u
A = [0,    1;
    -k/m, -c/m];
B = [0; 1/m];
C = [1, 0];   % output x(t)
D = 0;

fprintf('\nMatrix Α:\n');
disp(A);
fprintf('Matrix Β:\n');
disp(B);

% 
sys = ss(A, B, C, D);
G   = tf(sys);
fprintf('G(s):\n');
G

% Parameters for Prosomiosis
dt   = 5e-4;       %  (< 1e-3)
Tend = 20;         % duration [sec]
t    = 0:dt:Tend;  % time range

% Input u(t) = 5*sin(2.5*t) 
u = 5 * sin(2.5 * t);

% ODE solver (ode45) 
odefun = @(t_s, x_s) A*x_s + B*(5*sin(2.5*t_s));
x0 = [0; 0];  % initial condition

opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-9, 'MaxStep', dt);
[t_ode, X_ode] = ode45(odefun, [0, Tend], x0, opts);

x_pos = X_ode(:, 1);   %  x(t)
x_vel = X_ode(:, 2);   % x_dot(t)

% Plots
figure('Name', 'Θέμα 1 - Καταστάσεις Συστήματος', 'NumberTitle', 'off', ...
       'Position', [100 100 900 600]);

subplot(2,1,1);
plot(t_ode, x_pos, 'b', 'LineWidth', 1.5);
xlabel('Time t [sec]'); ylabel('x(t) [m]');
title(sprintf('Displacement x(t)  |  m=%.2f, k=%.2f, c=%.2f', m, k, c));
grid on; legend('x(t)');

subplot(2,1,2);
plot(t_ode, x_vel, 'r', 'LineWidth', 1.5);
xlabel('Time t [sec]'); ylabel('\dot{x}(t) [m/s]');
title('Velocity \dot{x}(t)');
grid on; legend('\dot{x}(t)');

sgtitle('System Response', 'FontSize', 14, 'FontWeight', 'bold');

%% Parameter Evaluation with Least Squares
fprintf('\nRequirement 2\n');

% Sampling with Ts = 0.05 sec 
Ts     = 0.05;
t_samp = 0:Ts:Tend;
N      = length(t_samp);

% interpolation of ode 
x_s    = interp1(t_ode, x_pos, t_samp, 'spline');  % displacement
xd_s   = interp1(t_ode, x_vel, t_samp, 'spline');  % velocity
u_s    = 5 * sin(2.5 * t_samp);                     % input

% acceleration x_ddot 
xdd_s  = gradient(xd_s, Ts);

% LEAST SQUARES FORMULA
% m*x_dd + c*x_d + k*x = u
% => [x_dd, x_d, x] * [m; c; k] = u
% => Φ * θ = Y,  θ = (Φ'Φ)^-1 * Φ'*Y

Phi = [xdd_s', xd_s', x_s'];   % (N x 3)
Y   = u_s';                      

theta_hat = (Phi' * Phi) \ (Phi' * Y);  % LS 

m_hat = theta_hat(1);
c_hat = theta_hat(2);
k_hat = theta_hat(3);

fprintf('Real Parameters:  m=%.4f, k=%.4f, c=%.4f\n', m, k, c);
fprintf('Estimated Parameters: m=%.4f, k=%.4f, c=%.4f\n', m_hat, k_hat, c_hat);
fprintf('Error %%:  m=%.4f%%, k=%.4f%%, c=%.4f%%\n', ...
    abs(m_hat-m)/m *100, abs(k_hat-k)/k *100, abs(c_hat-c)/c *100);

% Prosomiosis
A_hat = [0,      1;
        -k_hat/m_hat, -c_hat/m_hat];
B_hat = [0; 1/m_hat];

odefun_hat = @(t_s, x_s_v) A_hat*x_s_v + B_hat*(5*sin(2.5*t_s));
[t_hat, X_hat] = ode45(odefun_hat, [0, Tend], x0, opts);

x_hat = interp1(t_hat, X_hat(:,1), t_ode, 'spline');
ex    = x_pos - x_hat;

% Plots
figure('Name', ' x(t) and xhat(t)', 'NumberTitle', 'off', ...
       'Position', [100 100 900 700]);

subplot(3,1,1);
plot(t_ode, x_pos, 'b', 'LineWidth', 1.5); hold on;
plot(t_ode, x_hat, 'r--', 'LineWidth', 1.5);
xlabel('t [sec]'); ylabel('x(t) [m]');
title('Displacement: Real and Estimated System');
legend('x(t) - Real', '\hat{x}(t) - LS Estimation');
grid on;

subplot(3,1,2);
plot(t_ode, x_hat, 'r--', 'LineWidth', 1.5);
xlabel('t [sec]'); ylabel('\hat{x}(t) [m]');
title('Estimated Response \hat{x}(t)');
grid on; legend('\hat{x}(t)');

subplot(3,1,3);
plot(t_ode, ex, 'k', 'LineWidth', 1.2);
xlabel('t [sec]'); ylabel('e_x(t) [m]');
title('Response error e_x(t) = x(t) - \hat{x}(t)');
grid on; legend('e_x(t)');

sgtitle('Parameter Estimation (T_s = 0.05 sec)', ...
        'FontSize', 13, 'FontWeight', 'bold');


%%Requirement 2b
fprintf('\nRequirement 2b\n');

Ts_vec = [0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2];
err_m  = zeros(size(Ts_vec));
err_k  = zeros(size(Ts_vec));
err_c  = zeros(size(Ts_vec));

for i = 1:length(Ts_vec)
    Ts_i   = Ts_vec(i);
    t_si   = 0:Ts_i:Tend;
    
    x_si   = interp1(t_ode, x_pos, t_si, 'spline');
    xd_si  = interp1(t_ode, x_vel, t_si, 'spline');
    u_si   = 5 * sin(2.5 * t_si);
    xdd_si = gradient(xd_si, Ts_i);
    
    Phi_i  = [xdd_si', xd_si', x_si'];
    Y_i    = u_si';
    
    try
        th_i = (Phi_i' * Phi_i) \ (Phi_i' * Y_i);
        err_m(i) = abs(th_i(1) - m) ;
        err_k(i) = abs(th_i(3) - k) ;
        err_c(i) = abs(th_i(2) - c) ;
    catch
        err_m(i) = NaN; err_k(i) = NaN; err_c(i) = NaN;
    end
    
    fprintf('Ts=%.3f: err_m=%.4f%%, err_k=%.4f%%, err_c=%.4f%%\n', ...
        Ts_i, err_m(i), err_k(i), err_c(i));
end

figure('Name', 'Impact of Ts', 'NumberTitle', 'off', ...
       'Position', [100 100 900 500]);
semilogx(Ts_vec, err_m, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 7); hold on;
semilogx(Ts_vec, err_k, 'r-s', 'LineWidth', 1.5, 'MarkerSize', 7);
semilogx(Ts_vec, err_c, 'g-^', 'LineWidth', 1.5, 'MarkerSize', 7);
xlabel('Sampling Period T_s [sec]', 'FontSize', 12);
ylabel('Estimation Error ', 'FontSize', 12);
title('Estimation Error vs Sampling Period', ...
      'FontSize', 13, 'FontWeight', 'bold');
legend('Error in m', 'Error in k', 'Error in c', 'Location', 'northwest');
grid on;


%% Requirement 2c
fprintf('\nRequirement 2c\n');

rng(42);  

Ts_n   = 0.05;
t_sn   = 0:Ts_n:Tend;
x_sn   = interp1(t_ode, x_pos, t_sn, 'spline');
xd_sn  = interp1(t_ode, x_vel, t_sn, 'spline');
u_sn   = 5 * sin(2.5 * t_sn);

% Different noise levels (SNR ~ 40, 20, 10 dB)
SNR_levels = [40, 20, 10];
noise_std  = std(x_sn) ./ (10.^(SNR_levels/20));

fprintf('\n%-10s %-12s %-12s %-12s %-12s %-12s %-12s\n', ...
    'SNR[dB]', 'm_hat', 'k_hat', 'c_hat', 'err_m%', 'err_k%', 'err_c%');
fprintf('%s\n', repmat('-', 1, 82));

% without noise - baseline
xdd_sn = gradient(xd_sn, Ts_n);
Phi_n  = [xdd_sn', xd_sn', x_sn'];
Y_n    = u_sn';
th_0   = (Phi_n' * Phi_n) \ (Phi_n' * Y_n);
fprintf('%-10s %-12.5f %-12.5f %-12.5f %-12.5f %-12.5f %-12.5f\n', ...
    'No noise', th_0(1), th_0(3), th_0(2), ...
    abs(th_0(1)-m)/m*100, abs(th_0(3)-k)/k*100, abs(th_0(2)-c)/c*100);

m_noise = zeros(1, length(SNR_levels));
k_noise = zeros(1, length(SNR_levels));
c_noise = zeros(1, length(SNR_levels));

for i = 1:length(SNR_levels)
    n_x  = noise_std(i) * randn(size(x_sn));
    n_xd = noise_std(i) * randn(size(xd_sn));
    
    x_n  = x_sn  + n_x;
    xd_n = xd_sn + n_xd;
    xdd_n = gradient(xd_n, Ts_n);
    
    Phi_ni = [xdd_n', xd_n', x_n'];
    th_i   = (Phi_ni' * Phi_ni) \ (Phi_ni' * Y_n);
    
    m_noise(i) = th_i(1);
    k_noise(i) = th_i(3);
    c_noise(i) = th_i(2);
    
    fprintf('%-10d %-12.5f %-12.5f %-12.5f %-12.5f %-12.5f %-12.5f\n', ...
        SNR_levels(i), th_i(1), th_i(3), th_i(2), ...
        abs(th_i(1)-m)/m*100, abs(th_i(3)-k)/k*100, abs(th_i(2)-c)/c*100);
end

% plots
figure('Name', 'Impact of Noise in Sampling', 'NumberTitle', 'off', ...
       'Position', [100 100 900 600]);

param_names = {'m', 'k', 'c'};
true_vals   = [m, k, c];
est_no_noise = [th_0(1), th_0(3), th_0(2)];
est_noise    = [m_noise; k_noise; c_noise]';  % (N_snr x 3)

for p = 1:3
    subplot(1,3,p);
    vals = [est_no_noise(p), est_noise(:,p)'];
    snr_labels = {'Clean', '40dB', '20dB', '10dB'};
    bar(vals, 'FaceColor', [0.3 0.5 0.8]);
    hold on;
    yline(true_vals(p), 'r--', 'LineWidth', 2, 'Label', ['True: ' num2str(true_vals(p))]);
    set(gca, 'XTickLabel', snr_labels, 'XTick', 1:4);
    ylabel(['Value of ' param_names{p}]);
    xlabel('Level of Noise');
    title(['Estimation of ' param_names{p}]);
    grid on;
end

sgtitle('Impact of White Gaussian Noise', ...
        'FontSize', 13, 'FontWeight', 'bold');


% x(t) vs x_hat(t) with and without noise


rng(42);

Ts_n   = 0.05;
t_sn   = 0:Ts_n:Tend;
x_sn   = interp1(t_ode, x_pos, t_sn, 'spline');
xd_sn  = interp1(t_ode, x_vel, t_sn, 'spline');
u_sn   = 5 * sin(2.5 * t_sn);

% estimation without noise
xdd_clean  = gradient(xd_sn, Ts_n);
Phi_clean  = [xdd_clean', xd_sn', x_sn'];
th_clean   = (Phi_clean' * Phi_clean) \ (Phi_clean' * u_sn');
A_clean = [0, 1; -th_clean(3)/th_clean(1), -th_clean(2)/th_clean(1)];
B_clean = [0; 1/th_clean(1)];
[~, X_clean_sim] = ode45(@(ts,xs) A_clean*xs + B_clean*(5*sin(2.5*ts)), [0 Tend], [0;0], opts);
x_hat_clean = interp1(linspace(0,Tend,length(X_clean_sim)), X_clean_sim(:,1), t_ode, 'spline');

% estimation with noise
SNR_demo   = 20;
noise_std  = std(x_sn) / (10^(SNR_demo/20));
x_noisy    = x_sn  + noise_std * randn(size(x_sn));
xd_noisy   = xd_sn + noise_std * randn(size(xd_sn));
xdd_noisy  = gradient(xd_noisy, Ts_n);
Phi_noisy  = [xdd_noisy', xd_noisy', x_noisy'];
th_noisy   = (Phi_noisy' * Phi_noisy) \ (Phi_noisy' * u_sn');
A_noisy = [0, 1; -th_noisy(3)/th_noisy(1), -th_noisy(2)/th_noisy(1)];
B_noisy = [0; 1/th_noisy(1)];
[~, X_noisy_sim] = ode45(@(ts,xs) A_noisy*xs + B_noisy*(5*sin(2.5*ts)), [0 Tend], [0;0], opts);
x_hat_noisy = interp1(linspace(0,Tend,length(X_noisy_sim)), X_noisy_sim(:,1), t_ode, 'spline');

% errors
ex_clean = x_pos - x_hat_clean;
ex_noisy = x_pos - x_hat_noisy;

% plot with and without noise
figure('Name','Comparison with/out Noise','Position',[50 50 1000 800]);


subplot(2,2,1);
plot(t_ode, x_pos, 'b', 'LineWidth', 2); hold on;
plot(t_ode, x_hat_clean, 'r--', 'LineWidth', 1.5);
xlabel('t [sec]'); ylabel('x(t) [m]');
title('Without Noise: x(t) vs \hat{x}(t)', 'FontSize', 11);
legend('x(t) ', '\hat{x}(t) ', 'Location', 'best');
grid on; xlim([0 Tend]);
text(1, -1.1, sprintf('\\hat{m}=%.4f, \\hat{k}=%.4f, \\hat{c}=%.4f', ...
    th_clean(1), th_clean(3), th_clean(2)), 'FontSize', 9, 'Color', 'k');

subplot(2,2,3);
plot(t_ode, ex_clean, 'k', 'LineWidth', 1.5);
yline(0, 'b--'); 
xlabel('t [sec]'); ylabel('e_x(t) [m]');
title(' e_x(t) without noise', 'FontSize', 11);
legend(sprintf('max|e| = %.5f m', max(abs(ex_clean))));
grid on; xlim([0 Tend]);

% with noise
subplot(2,2,2);
plot(t_ode, x_pos, 'b', 'LineWidth', 2); hold on;
plot(t_ode, x_hat_noisy, 'r--', 'LineWidth', 1.5);
xlabel('t [sec]'); ylabel('x(t) [m]');
title(sprintf('With Noise (SNR=%ddB): x(t) vs \\hat{x}(t)', SNR_demo), 'FontSize', 11);
legend('x(t) ', '\hat{x}(t) ', 'Location', 'best');
grid on; xlim([0 Tend]);
%text(1, -1.1, sprintf('\\hat{m}=%.4f, \\hat{k}=%.4f, \\hat{c}=%.4f', ...
   % th_noisy(1), th_noisy(3), th_noisy(2)), 'FontSize', 9, 'Color', 'r');

subplot(2,2,4);
plot(t_ode, ex_noisy, 'k', 'LineWidth', 1.5);
yline(0, 'b--');
xlabel('t [sec]'); ylabel('e_x(t) [m]');
title(sprintf(' e_x(t) with noise', SNR_demo), 'FontSize', 11);
legend(sprintf('max|e| = %.4f m', max(abs(ex_noisy))));
grid on; xlim([0 Tend]);

sgtitle('Estimation with and without Noise', ...
        'FontSize', 13, 'FontWeight', 'bold');



fprintf('\nResult:\n');
fprintf('Without Noise: m=%.5f, k=%.5f, c=%.5f\n', th_clean(1), th_clean(3), th_clean(2));
fprintf('With Noise %ddB: m=%.5f, k=%.5f, c=%.5f\n', SNR_demo, th_noisy(1), th_noisy(3), th_noisy(2));
