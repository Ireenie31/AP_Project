%% COMBINED CANCER EVOLUTION, SPATIAL VISUALIZATION & NUMERICAL METHODS SCRIPT
clear; clc; close all;

%% 
%  PART 1: PARAMETER SENSITIVITY & TURNOVER ANALYSIS

% Biological Parameters
l = 0.2;            % Birth rate
M = 10^9;           % Detection size
N0 = 10^2;          % Initial seed size
mu = 10^-4;         % Mutation rate

% --- Figure 1: Turnover dependence ---
dl = linspace(0, 0.98, 200); % Turnover ratio (d/l)
factor = (mu * log(M / N0)) ./ (l * (1 - dl));
R1 = M * factor;
R2 = M * (factor.^2);
R3 = M * (factor.^3);

figure(1);
plot(dl, log10(R1), 'b-',  'LineWidth', 1.5); hold on;
plot(dl, log10(R2), 'r--', 'LineWidth', 1.5);
plot(dl, log10(R3), 'g-.', 'LineWidth', 1.5);
xlabel('d/l'); ylabel('Log_{10} R(t^*)');
xlim([0, 1]); ylim([2, 9]); grid on;
legend('1 drug', '2 drugs', '3 drugs', 'Location', 'southeast');
title('Figure 1: Turnover Dependence');

% Figure 2: Parameter sensitivity
d = 0.1;
% 2a: Mutation rate sweep
mu_range = logspace(-10, -4, 100);
factor_mu = (mu_range * log(M / N0)) / (l * (1 - d/l));

figure(2);
subplot(1, 2, 1);
plot(mu_range, log10(M * factor_mu),    'b-',  'LineWidth', 1.5); hold on;
plot(mu_range, log10(M * factor_mu.^2), 'r--', 'LineWidth', 1.5);
plot(mu_range, log10(M * factor_mu.^3), 'g-.', 'LineWidth', 1.5);
set(gca, 'XScale', 'log');
xlabel('\mu'); ylabel('Log_{10} R(t^*)'); grid on;
legend('1 drug', '2 drugs', '3 drugs', 'Location', 'southeast');
title('Figure 2(a): Mutation Rate Sensitivity');

% 2b: Detection size sweep
M_range = logspace(9, 13, 100);
factor_M = (mu * log(M_range / N0)) / (l * (1 - d/l));

subplot(1, 2, 2);
plot(M_range, log10(M_range .* factor_M),    'b-',  'LineWidth', 1.5); hold on;
plot(M_range, log10(M_range .* factor_M.^2), 'r--', 'LineWidth', 1.5);
plot(M_range, log10(M_range .* factor_M.^3), 'g-.', 'LineWidth', 1.5);
set(gca, 'XScale', 'log');
xlabel('M'); ylabel('Log_{10} R(t^*)'); grid on;
legend('1 drug', '2 drugs', '3 drugs', 'Location', 'southeast');
title('Figure 2(b): Detection Size Sensitivity');


%% 
%  PART 2: DYNAMIC TREATMENT STRATEGIES (ODE SIMULATIONS)

tspan = [0 100];
K1 = 1; K2 = 1; h_treat = 0.5;

% --- Low-turnover setup (d = 0.1) ---
d_low = 0.1;
R1_init = (M * mu * log(M/N0)) / (l - d_low);
R2_init = R1_init;
R_init  = M * ((mu * log(M/N0)) / (l - d_low))^2;
y0_low  = [M; R1_init; R2_init; R_init];

% Low-turnover simulations
[time_ctrl1,  drug_ctrl1]  = ode45(@(t, y) cancer_ode(t, y, l, d_low, mu, h_treat, 0,   0, K1, K2), tspan, y0_low);
[time_mono1,  drug_mono1]  = ode45(@(t, y) cancer_ode(t, y, l, d_low, mu, h_treat, 150, 0, K1, K2), tspan, y0_low);
[time_comb1,  drug_comb1]  = ode45(@(t, y) cancer_ode(t, y, l, d_low, mu, h_treat, 150, 1, K1, K2), tspan, y0_low);
[time_comb2,  drug_comb2]  = ode45(@(t, y) cancer_ode(t, y, l, d_low, mu, h_treat, 150, 2, K1, K2), tspan, y0_low);

figure(3);
subplot(1, 2, 1);
plot(time_ctrl1, drug_ctrl1(:, 4), 'r--', 'LineWidth', 1.5); hold on;
plot(time_mono1, drug_mono1(:, 4), 'b-',  'LineWidth', 1.5);
xlabel('t'); ylabel('R(t)'); 
title('Figure 3(a): Monotherapy'); 
legend('No Treatment', 'Drug-1 Treatment'); grid on;

subplot(1, 2, 2);
plot(time_comb1, drug_comb1(:, 4), 'r--', 'LineWidth', 1.5); hold on;
plot(time_comb2, drug_comb2(:, 4), 'b--', 'LineWidth', 1.5);
xlabel('t'); ylabel('R(t)'); title('Figure 3(b): Combination Therapy'); 
legend('Drug-1 & Drug-2 (1x)', 'Drug-1 & Drug-2 (2x)'); grid on;

% High-turnover setup (d = 0.199)
d_high  = 0.199;
R1_high = (M * mu * log(M/N0)) / (l - d_high);
R_high  = M * ((mu * log(M/N0)) / (l - d_high))^2;
y0_high = [M; R1_high; R1_high; R_high];

% High-turnover simulations
[time_ctrl_h,  drug_ctrl_h]  = ode45(@(t, y) cancer_ode(t, y, l, d_high, mu, h_treat, 0,   0, K1, K2), tspan, y0_high);
[time_mono_h,  drug_mono_h]  = ode45(@(t, y) cancer_ode(t, y, l, d_high, mu, h_treat, 150, 0, K1, K2), tspan, y0_high);
[time_comb1_h, drug_comb1_h] = ode45(@(t, y) cancer_ode(t, y, l, d_high, mu, h_treat, 150, 1, K1, K2), tspan, y0_high);
[time_comb2_h, drug_comb2_h] = ode45(@(t, y) cancer_ode(t, y, l, d_high, mu, h_treat, 150, 2, K1, K2), tspan, y0_high);

figure(4);
subplot(1, 2, 1);
plot(time_ctrl_h, drug_ctrl_h(:, 4), 'r--', 'LineWidth', 1.5); hold on;
plot(time_mono_h, drug_mono_h(:, 4), 'b-',  'LineWidth', 1.5);
xlabel('t'); ylabel('R(t)'); 
title('Figure 4(a): High Turnover Monotherapy'); 
legend('No Treatment', 'Drug-1 Treatment'); grid on;

subplot(1, 2, 2);
plot(time_comb1_h, drug_comb1_h(:, 4), 'r--', 'LineWidth', 1.5); hold on;
plot(time_comb2_h, drug_comb2_h(:, 4), 'b--', 'LineWidth', 1.5);
xlabel('t'); ylabel('R(t)'); 
title('Figure 4(b): High Turnover Combination'); 
legend('Drug-1 & Drug-2 (1x)', 'Drug-1 & Drug-2 (2x)'); grid on;


%% 
%  PART 3: SPATIAL GRID & BIOLOGICAL TUMOR GROWTH ANIMATION
x = -3:0.1:3;
y = -3:0.1:3;
[X, Y] = meshgrid(x, y);
R = sqrt(X.^2 + Y.^2);

term = (mu * log(M / N0)) / (l * (1 - d/l));
Resistant_Density = (M * term) .* exp(-R.^2);

% Static Spatial Plots (Figure 5) 
figure(5);
subplot(2, 2, 1); surf(X, Y, Resistant_Density); title('Surface Plot'); grid on;
subplot(2, 2, 2); mesh(X, Y, Resistant_Density); title('Wireframe Mesh'); grid on;
subplot(2, 2, 3); [c, h] = contour(X, Y, Resistant_Density); clabel(c, h); title('2D Contour Map'); grid on;
subplot(2, 2, 4); imagesc(x, y, Resistant_Density); axis xy; title('2D Heatmap'); colorbar;

% Animated Radial Tumor Expansion (Figure 6)
figure(6);
t_span = 0:2:30;
for t = t_span
    spread = 1 + 0.03 * t; 
    height_factor = 1 + 0.02 * t;
    Z_time = (M * term * height_factor) .* exp(-R.^2 ./ spread);
    
    subplot(1, 2, 1);
    surf(X, Y, Z_time);
    zlim([0, M * term * 2.5]);
    xlabel('X Position'); ylabel('Y Position'); zlabel('Cell Density');
    title(sprintf('3D Growth (Time = %d)', t));
    grid on;
    
    subplot(1, 2, 2);
    [c, h] = contour(X, Y, Z_time, 10);
    clabel(c, h);
    xlabel('X Position'); ylabel('Y Position');
    title(sprintf('2D Contours (Time = %d)', t));
    grid on;
    
    drawnow;
    pause(0.01);
end


%% 
%  PART 4: NUMERICAL METHODS COMPARISON ON DOUBLE-RESISTANT CELLS R(t)
h_num = 1.0;                  
t_num = 0:h_num:100;          
N_steps = length(t_num);

y_euler = zeros(4, N_steps);
y_imp   = zeros(4, N_steps);

y_euler(:, 1) = y0_low;
y_imp(:, 1)   = y0_low;
D1_test = 150; D2_test = 0;

for i = 1:(N_steps - 1)
    t_curr = t_num(i);
    
    % Standard Euler Step
    dydt_eul = cancer_ode(t_curr, y_euler(:, i), l, d_low, mu, h_treat, D1_test, D2_test, K1, K2);
    y_euler(:, i+1) = y_euler(:, i) + h_num * dydt_eul;
    
    % Improved Euler Step (Predictor-Corrector)
    k1 = cancer_ode(t_curr, y_imp(:, i), l, d_low, mu, h_treat, D1_test, D2_test, K1, K2);
    y_predict = y_imp(:, i) + h_num * k1;
    k2 = cancer_ode(t_num(i+1), y_predict, l, d_low, mu, h_treat, D1_test, D2_test, K1, K2);
    y_imp(:, i+1) = y_imp(:, i) + (h_num / 2) * (k1 + k2);
end

R_euler_cells = y_euler(4, :);
R_imp_cells   = y_imp(4, :);

figure(7);
plot(time_mono1, drug_mono1(:, 4), 'k-',  'LineWidth', 2); hold on;
plot(t_num, R_euler_cells,        'r--o', 'LineWidth', 1.2, 'MarkerSize', 4);
plot(t_num, R_imp_cells,          'b-s',  'LineWidth', 1.2, 'MarkerSize', 4);
xlabel('Time t (days)'); ylabel('Double-Resistant Cells R(t)');
title('Figure 7: Numerical Solver Performance on Resistant Tumor Growth');
legend('ode45 (Benchmark)', 'Standard Euler', 'Improved Euler', 'Location', 'northwest');
grid on;


%% 
%  PART 5: ERROR & NUMERICAL STABILITY ANALYSIS
h_values = logspace(-2, 0.5, 20); 
max_err_euler = zeros(1, length(h_values));
max_err_imp   = zeros(1, length(h_values));

% Reference Benchmark (ode45 with tight tolerances)
options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
[~, y_ref] = ode45(@(t, y) cancer_ode(t, y, l, d_low, mu, h_treat, D1_test, D2_test, K1, K2), [0 100], y0_low, options);
R_ref_final = y_ref(end, 4);

for k = 1:length(h_values)
    hk = h_values(k);
    tk = 0:hk:100;
    N_k = length(tk);
    
    y_e = zeros(4, N_k); y_e(:, 1) = y0_low;
    y_i = zeros(4, N_k); y_i(:, 1) = y0_low;
    
    for i = 1:(N_k - 1)
        f_e = cancer_ode(tk(i), y_e(:, i), l, d_low, mu, h_treat, D1_test, D2_test, K1, K2);
        y_e(:, i+1) = y_e(:, i) + hk * f_e;
        
        f_i1 = cancer_ode(tk(i), y_i(:, i), l, d_low, mu, h_treat, D1_test, D2_test, K1, K2);
        y_pred = y_i(:, i) + hk * f_i1;
        f_i2 = cancer_ode(tk(i+1), y_pred, l, d_low, mu, h_treat, D1_test, D2_test, K1, K2);
        y_i(:, i+1) = y_i(:, i) + (hk/2) * (f_i1 + f_i2);
    end
    
    max_err_euler(k) = abs(y_e(4, end) - R_ref_final);
    max_err_imp(k)   = abs(y_i(4, end) - R_ref_final);
end

% Figure 8: Global Error Convergence (Log-Log Scale)
figure(8);
loglog(h_values, max_err_euler, 'r--o', 'LineWidth', 1.5); hold on;
loglog(h_values, max_err_imp,   'b-s', 'LineWidth', 1.5);
loglog(h_values, max_err_euler(1)*(h_values/h_values(1)),   'k:', 'LineWidth', 1.2);
loglog(h_values, max_err_imp(1)*(h_values/h_values(1)).^2, 'k-.', 'LineWidth', 1.2);

xlabel('Step Size h (days)');
ylabel('Absolute Error at t = 100 days');
title('Figure 8: Global Error Convergence Analysis');
legend('Standard Euler Error', 'Improved Euler Error', 'O(h) Reference Slope', 'O(h^2) Reference Slope', 'Location', 'northwest');
grid on;

% Numerical Stability & Eigenvalue Analysis
eff1 = D1_test / (K1 + D1_test);
eff2 = D2_test / (K2 + D2_test);

J = [ (l - d_low - h_treat*(eff1 + eff2)),  0,                        0,                       0; ...
       mu,                                  (l - d_low - h_treat*eff2), 0,                       0; ...
       mu,                                  0,                        (l - d_low - h_treat*eff1), 0; ...
       0,                                   mu,                       mu,                      (l - d_low) ];

eigenvalues = eig(J);
lambda_max = max(abs(eigenvalues));
h_max_euler = 2 / lambda_max;

fprintf('\n--- PART 5: STABILITY ANALYSIS RESULTS ---\n');
fprintf('Eigenvalues of Jacobian J:\n');
disp(eigenvalues);
fprintf('Maximum stable step size for Standard Euler: h < %.4f days\n\n', h_max_euler);


%% 
%  PART 6: MULTI-SOLVER PERFORMANCE BENCHMARK & COMPARISON

t_end = 100;
h_fixed = 0.5;
t_fixed = 0:h_fixed:t_end;
N_bench = length(t_fixed);

% --- 1. Standard Euler Benchmark ---
tic;
y_eul_bench = zeros(4, N_bench); 
y_eul_bench(:, 1) = y0_low;
for i = 1:(N_bench - 1)
    f_val = cancer_ode(t_fixed(i), y_eul_bench(:, i), l, d_low, mu, h_treat, 150, 0, K1, K2);
    y_eul_bench(:, i+1) = y_eul_bench(:, i) + h_fixed * f_val;
end
time_euler = toc;

% --- 2. Improved Euler Benchmark ---
tic;
y_imp_bench = zeros(4, N_bench); 
y_imp_bench(:, 1) = y0_low;
for i = 1:(N_bench - 1)
    k1 = cancer_ode(t_fixed(i), y_imp_bench(:, i), l, d_low, mu, h_treat, 150, 0, K1, K2);
    y_pred = y_imp_bench(:, i) + h_fixed * k1;
    k2 = cancer_ode(t_fixed(i+1), y_pred, l, d_low, mu, h_treat, 150, 0, K1, K2);
    y_imp_bench(:, i+1) = y_imp_bench(:, i) + (h_fixed / 2) * (k1 + k2);
end
time_imp = toc;

% --- 3. ode45 Benchmark ---
tic;
opts_45 = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);
[t_45, y_45] = ode45(@(t, y) cancer_ode(t, y, l, d_low, mu, h_treat, 150, 0, K1, K2), [0 t_end], y0_low, opts_45);
time_ode45 = toc;

% --- 4. ode15s Benchmark ---
tic;
opts_15s = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);
[t_15s, y_15s] = ode15s(@(t, y) cancer_ode(t, y, l, d_low, mu, h_treat, 150, 0, K1, K2), [0 t_end], y0_low, opts_15s);
time_ode15s = toc;

% Accuracy Metrics
ref_R_final = y_45(end, 4);
rel_err_euler  = abs(y_eul_bench(4, end) - ref_R_final) / ref_R_final * 100;
rel_err_imp    = abs(y_imp_bench(4, end) - ref_R_final) / ref_R_final * 100;
rel_err_ode15s = abs(y_15s(end, 4) - ref_R_final) / ref_R_final * 100;

% Output Table

fprintf('SOLVER PERFORMANCE COMPARISON SUMMARY  \n');
fprintf('Solver         Type              Execution Time (s)   Final R(100) Error (%%)\n');
fprintf('-------------------------------------------------------------------------------\n');
fprintf('Euler          Fixed Step (O(h))   %15.6f    %20.4f %%\n', time_euler, rel_err_euler);
fprintf('Imp. Euler     Fixed Step (O(h^2)) %15.6f    %20.4f %%\n', time_imp, rel_err_imp);
fprintf('ode45          Adaptive RK45       %15.6f    %20.4f %% (Reference)\n', time_ode45, 0.0);
fprintf('ode15s         Adaptive Stiff      %15.6f    %20.4f %%\n', time_ode15s, rel_err_ode15s);

% Figure 9: Trajectory & Step-Size Comparison
figure(9);
subplot(2, 1, 1);
plot(t_45, y_45(:, 4), 'k-', 'LineWidth', 2); hold on;
plot(t_15s, y_15s(:, 4), 'g--', 'LineWidth', 1.5);
plot(t_fixed, y_imp_bench(4, :), 'b:', 'LineWidth', 1.5);
plot(t_fixed, y_eul_bench(4, :), 'r-.', 'LineWidth', 1.5);
xlabel('Time t (days)'); ylabel('Resistant Population R(t)');
title('Figure 9(a): Trajectory Comparison Across Solvers');
legend('ode45 (RK45)', 'ode15s (Stiff)', 'Improved Euler', 'Standard Euler', 'Location', 'northwest');
grid on;

dt_45  = diff(t_45);
dt_15s = diff(t_15s);

subplot(2, 1, 2);
stairs(t_45(1:end-1), dt_45, 'k-', 'LineWidth', 1.2); hold on;
stairs(t_15s(1:end-1), dt_15s, 'g--', 'LineWidth', 1.2);
xlabel('Time t (days)'); ylabel('Adaptive Step Size \Deltat');
title('Figure 9(b): Adaptive Step-Size Selection (ode45 vs ode15s)');
legend('ode45 Step Size', 'ode15s Step Size', 'Location', 'northeast');
grid on;


%% 
%  LOCAL ODE FUNCTION DEFINITION
function dydt = cancer_ode(~, y, l, d, mu, h, D1, D2, K1, K2)
    N  = y(1);  % Wild-type sensitive cells
    R1 = y(2);  % Single-drug mutant
    R2 = y(3);  % Single-drug mutant
    R  = y(4);  % Double-drug mutant
    
    eff1 = D1 / (K1 + D1);
    eff2 = D2 / (K2 + D2);
    
    dN   = (l - d - h * (eff1 + eff2)) * N;
    dR1  = (l - d - h * eff2) * R1 + mu * N;
    dR2  = (l - d - h * eff1) * R2 + mu * N;
    dR   = (l - d) * R + mu * R1 + mu * R2;
    
    dydt = [dN; dR1; dR2; dR];
end