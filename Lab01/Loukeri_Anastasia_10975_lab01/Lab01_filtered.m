
% second approach
%  ΣΗΜΕΙΩΣΗ: Τρέξε πρώτα το Lab01_main.m

%
%    m*x_dd + c*x_d + k*x = u
%  / Λ(s):
%  m * [s²/Λ(s)]x + c * [s/Λ(s)]x + k * [1/Λ(s)]x = [1/Λ(s)]u
%
%  
%  phi1 = s²/Λ(s) * x  (φιλτραρισμένη "επιτάχυνση")
%  phi2 = s/Λ(s)  * x  (φιλτραρισμένη "ταχύτητα")
%  phi3 = 1/Λ(s)  * x  (φιλτραρισμένη "θέση")
%  y_f  = 1/Λ(s)  * u  (φιλτραρισμένη "είσοδος")
%
%   Φ*θ = Y_f  =>  θ_hat = (Φ'Φ)^-1 * Φ'*Y_f
clc; close all; 
%% filter declaration
% poles -2, -3  =>  Λ(s) = (s+2)(s+3) = s²+5s+6
lambda1 = 5;
lambda0 = 6;
% Λ(s) = s^2 + lambda1*s + lambda0

fprintf('Filter: Λ(s) = s² + %.0fs + %.0f  (poles: -2, -3)\n', lambda1, lambda0);

%%2a
fprintf('\n2a\n');

Ts_f   = 0.05;
t_f    = (0:Ts_f:Tend)';
x_f    = interp1(t_ode, x_pos, t_f, 'spline');
u_f    = 5*sin(2.5*t_f);

% transfter function filters
den_L  = [1, lambda1, lambda0];   % Λ(s)

H1 = tf([1 0 0], den_L);   % s²/Λ(s)
H2 = tf([1 0],   den_L);   % s/Λ(s)
H3 = tf([1],     den_L);   % 1/Λ(s)

%simulation with lsim
phi1_f = lsim(H1, x_f, t_f);   % s²/Λ(s) * x
phi2_f = lsim(H2, x_f, t_f);   % s/Λ(s)  * x
phi3_f = lsim(H3, x_f, t_f);   % 1/Λ(s)  * x
y_filt = lsim(H3, u_f, t_f);   % 1/Λ(s)  * u

% 
skip = 20;
Phi_f  = [phi1_f(skip:end), phi2_f(skip:end), phi3_f(skip:end)];
Y_f    = y_filt(skip:end);

%Least Squares
th_filt = (Phi_f' * Phi_f) \ (Phi_f' * Y_f);

m_f = th_filt(1); c_f = th_filt(2); k_f = th_filt(3);

fprintf('Real:    m=%.5f, k=%.5f, c=%.5f\n', m, k, c);
fprintf('Estimation: m=%.5f, k=%.5f, c=%.5f\n', m_f, k_f, c_f);
fprintf('Error %%:          m=%.5f%%, k=%.5f%%, c=%.5f%%\n', ...
    abs(m_f-m)/m*100, abs(k_f-k)/k*100, abs(c_f-c)/c*100);

%simulation with estimated parameters
A_f = [0, 1; -k_f/m_f, -c_f/m_f];
B_f = [0; 1/m_f];
[~, X_f_sim] = ode45(@(ts,xs) A_f*xs + B_f*(5*sin(2.5*ts)), [0 Tend], [0;0], opts);
x_hat_f = interp1(linspace(0,Tend,length(X_f_sim)), X_f_sim(:,1), t_ode, 'spline');
ex_f    = x_pos - x_hat_f;

% x(t) vs x_hat(t) 
figure('Name','System Responses with Regression Filter','Position',[50 50 900 700]);

subplot(3,1,1);
plot(t_ode, x_pos, 'b', 'LineWidth', 2); hold on;
plot(t_ode, x_hat_f, 'r--', 'LineWidth', 1.5);
xlabel('t [sec]'); ylabel('x(t) [m]');
title('x(t) vs \hat{x}(t) ', 'FontSize', 12);
legend('x(t)', '\hat{x}(t) ', 'Location', 'best');
grid on; xlim([0 Tend]);

subplot(3,1,2);
plot(t_ode, x_hat_f, 'r', 'LineWidth', 1.8);
xlabel('t [sec]'); ylabel('\hat{x}(t) [m]');
title('Estimated Response \hat{x}(t)', 'FontSize', 12);
grid on; xlim([0 Tend]);

subplot(3,1,3);
plot(t_ode, ex_f, 'k', 'LineWidth', 1.5);
yline(0,'b--');
xlabel('t [sec]'); ylabel('e_x(t) [m]');
title('Error e_x(t) = x(t) − \hat{x}(t)', 'FontSize', 12);
legend(sprintf('max|e| = %.5f m', max(abs(ex_f))));
grid on; xlim([0 Tend]);

sgtitle(sprintf(' \\hat{m}=%.4f  \\hat{k}=%.4f  \\hat{c}=%.4f', ...
    m_f, k_f, c_f), 'FontSize', 13, 'FontWeight', 'bold');

%%2b
fprintf('\n2b\n');

Ts_vec = [0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2];
err_m_filt = zeros(size(Ts_vec));
err_k_filt = zeros(size(Ts_vec));
err_c_filt = zeros(size(Ts_vec));

for i = 1:length(Ts_vec)
    Ts_i  = Ts_vec(i);
    t_i   = (0:Ts_i:Tend)';
    x_i   = interp1(t_ode, x_pos, t_i, 'spline');
    u_i   = 5*sin(2.5*t_i);
    
    try
        p1 = lsim(H1, x_i, t_i);
        p2 = lsim(H2, x_i, t_i);
        p3 = lsim(H3, x_i, t_i);
        yf = lsim(H3, u_i, t_i);
        
        sk = min(20, floor(length(t_i)/5));
        Ph = [p1(sk:end), p2(sk:end), p3(sk:end)];
        Yv = yf(sk:end);
        
        th_i = (Ph'*Ph) \ (Ph'*Yv);
        err_m_filt(i) = abs(th_i(1)-m);
        err_k_filt(i) = abs(th_i(3)-k);
        err_c_filt(i) = abs(th_i(2)-c);
    catch
        err_m_filt(i) = NaN;
        err_k_filt(i) = NaN;
        err_c_filt(i) = NaN;
    end
    fprintf('Ts=%.3f: err_m=%.4f%%, err_k=%.4f%%, err_c=%.4f%%\n', ...
        Ts_i, err_m_filt(i), err_k_filt(i), err_c_filt(i));
end



figure();
plot(Ts_vec, err_m_filt, 'b-o',  'LineWidth', 2.0, 'MarkerSize', 7, 'MarkerFaceColor','b', 'DisplayName', 'm');
hold on;
plot(Ts_vec, err_k_filt, 'r-s',  'LineWidth', 2.0, 'MarkerSize', 7, 'MarkerFaceColor','r', 'DisplayName', 'k');
hold on;
plot(Ts_vec, err_c_filt, 'g-^',  'LineWidth', 2.0, 'MarkerSize', 7, 'MarkerFaceColor','g', 'DisplayName', ' c');

xlabel('Sampling Period T_s [sec]', 'FontSize', 12);
ylabel('Estimation Error ', 'FontSize', 12);
title(' Estimation Error with Regression Filter', ...
    'FontSize', 13, 'FontWeight', 'bold');
legend('Location', 'northwest', 'NumColumns', 2);
grid on;
%2c
fprintf('\n2c\n');

rng(42);
Ts_n  = 0.05;
t_n   = (0:Ts_n:Tend)';
x_n   = interp1(t_ode, x_pos, t_n, 'spline');
u_n   = 5*sin(2.5*t_n);

SNR_levels = [40, 20, 10];
noise_std   = std(x_n) ./ (10.^(SNR_levels/20));   % noise std for x(t)
noise_std_u = std(u_n) ./ (10.^(SNR_levels/20));   % noise std for u(t)

m_filt_n = zeros(1,3); k_filt_n = zeros(1,3); c_filt_n = zeros(1,3);

for i = 1:3
    x_noisy = x_n + noise_std(i)  * randn(size(x_n));   % noisy x(t)
    u_noisy = u_n + noise_std_u(i)* randn(size(u_n));   % noisy u(t)
    
    p1n = lsim(H1, x_noisy, t_n);
    p2n = lsim(H2, x_noisy, t_n);
    p3n = lsim(H3, x_noisy, t_n);
    yfn = lsim(H3, u_noisy, t_n);   % noisy u(t)
    
    Ph = [p1n(skip:end), p2n(skip:end), p3n(skip:end)];
    Yv = yfn(skip:end);
    th = (Ph'*Ph) \ (Ph'*Yv);
    
    m_filt_n(i) = th(1); c_filt_n(i) = th(2); k_filt_n(i) = th(3);
    
    fprintf('SNR=%ddB: m=%.5f (%.3f%%), k=%.5f (%.3f%%), c=%.5f (%.3f%%)\n', ...
        SNR_levels(i), th(1), abs(th(1)-m)/m*100, ...
        th(3), abs(th(3)-k)/k*100, th(2), abs(th(2)-c)/c*100);
end

%% 2c — Bar charts of estimates vs true values for different SNR levels

SNR_labels = {'SNR 40dB', 'SNR 20dB', 'SNR 10dB'};

figure('Name','Bar Charts per Parameter for different SNR levels','Position',[50 50 1100 750]);

%--- m ---
subplot(3,1,1);
bar_data_m = [m_filt_n(1), m; m_filt_n(2), m; m_filt_n(3), m];
b = bar(bar_data_m, 'grouped');
b(1).FaceColor = [0.2 0.5 0.9];
b(2).FaceColor = [0.9 0.2 0.2];
set(gca, 'XTickLabel', SNR_labels, 'FontSize', 10);
ylabel('m [kg]');
title('Estimate of m vs True Value', 'FontSize', 11);
legend('Estimate \hat{m}', sprintf('True m = %.4f', m), 'Location', 'best');
grid on;

xtips = b(1).XEndPoints;
ytips = b(1).YEndPoints;
labels_m = arrayfun(@(v) sprintf('%.2f%%', abs(v-m)/m*100), m_filt_n, 'UniformOutput', false);
text(xtips, ytips, labels_m, 'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', 'FontSize', 9, 'Color','k');

%--- k ---
subplot(3,1,2);
bar_data_k = [k_filt_n(1), k; k_filt_n(2), k; k_filt_n(3), k];
b = bar(bar_data_k, 'grouped');
b(1).FaceColor = [0.2 0.75 0.4];
b(2).FaceColor = [0.9 0.2 0.2];
set(gca, 'XTickLabel', SNR_labels, 'FontSize', 10);
ylabel('k [N/m]');
title('Estimate of k vs True Value', 'FontSize', 11);
legend('Estimate \hat{k}', sprintf('True k = %.4f', k), 'Location', 'best');
grid on;

xtips = b(1).XEndPoints;
ytips = b(1).YEndPoints;
labels_k = arrayfun(@(v) sprintf('%.2f%%', abs(v-k)/k*100), k_filt_n, 'UniformOutput', false);
text(xtips, ytips, labels_k, 'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', 'FontSize', 9, 'Color','k');

%
subplot(3,1,3);
bar_data_c = [c_filt_n(1), c; c_filt_n(2), c; c_filt_n(3), c];
b = bar(bar_data_c, 'grouped');
b(1).FaceColor = [0.85 0.6 0.1];
b(2).FaceColor = [0.9 0.2 0.2];
set(gca, 'XTickLabel', SNR_labels, 'FontSize', 10);
ylabel('c [N·s/m]');
title('Estimate of c vs True Value', 'FontSize', 11);
legend('Estimate \hat{c}', sprintf('True c = %.4f', c), 'Location', 'best');
grid on;

xtips = b(1).XEndPoints;
ytips = b(1).YEndPoints;
labels_c = arrayfun(@(v) sprintf('%.2f%%', abs(v-c)/c*100), c_filt_n, 'UniformOutput', false);
text(xtips, ytips, labels_c, 'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', 'FontSize', 9, 'Color','k');

sgtitle('Parameter Estimates vs True Values — Regression Filter ', ...
    'FontSize', 13, 'FontWeight', 'bold');

%% 2c — Noisy x(t) vs Estimated x_hat(t) for each SNR level

figure('Name','Noisy vs Estimated Response per SNR Level','Position',[50 50 1000 850]);

for i = 1:3
    % Reconstruct noisy signals (same seed as estimation loop)
    rng(42);
    x_noisy_i = x_n + noise_std(i)  * randn(size(x_n));
    u_noisy_i = u_n + noise_std_u(i)* randn(size(u_n));

    % Simulate x_hat using estimated parameters and CLEAN u (to assess model quality)
    A_ni = [0, 1; -k_filt_n(i)/m_filt_n(i), -c_filt_n(i)/m_filt_n(i)];
    B_ni = [0; 1/m_filt_n(i)];
    [~, X_ni_sim] = ode45(@(ts,xs) A_ni*xs + B_ni*(5*sin(2.5*ts)), [0 Tend], [0;0], opts);
    x_hat_ni = interp1(linspace(0,Tend,length(X_ni_sim)), X_ni_sim(:,1), t_n, 'spline');

    subplot(3,1,i);
    plot(t_n, x_noisy_i,  'Color', [0.6 0.6 0.6], 'LineWidth', 1.0); hold on;
    plot(t_ode, x_pos,    'b',   'LineWidth', 1.8);
    plot(t_n,   x_hat_ni, 'r--', 'LineWidth', 1.8);
    xlabel('t [sec]'); ylabel('x [m]');
    title(sprintf('SNR = %d dB  |  \\hat{m}=%.4f, \\hat{k}=%.4f, \\hat{c}=%.4f  (noise on x & u)', ...
        SNR_levels(i), m_filt_n(i), k_filt_n(i), c_filt_n(i)), 'FontSize', 11);
    legend('Noisy x(t)', 'True x(t)', 'Estimated \hat{x}(t)', 'Location', 'best');
    grid on; xlim([0 Tend]);
end

sgtitle('Noisy x(t) vs Estimated \hat{x}(t) — Regression Filter (2c)', ...
    'FontSize', 13, 'FontWeight', 'bold');