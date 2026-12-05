%% =========================================================================
%  EX09: MULTISTAGE LAUNCH VEHICLE SIZING (TSIOLKOVSKY OPTIMIZATION)
%  =========================================================================
%  Sizes a launch vehicle to deliver a 2,700 kg payload to LEO (Delta-V =
%  9.402 km/s) using identical-stage propulsion and structural ratios:
%    1. Single-Stage-to-Orbit (SSTO) feasibility & structural Delta-V ceiling
%    2. Optimal 2-stage equal-Delta-V vehicle mass breakdown (GLOW, m_p, m_s)
%    3. Parametric N-stage trade-off (N = 2..5 stages)
%  =========================================================================

clear; clc; close all;

%% 1. Mission & Propulsion Parameters
m_pay    = 2700;     % Payload mass [kg]
Isp      = 295;      % Specific impulse [s]
r_struct = 0.085;    % Structural-to-propellant mass ratio (m_s / m_p) [-]
dV_total = 9.402;    % Total mission Delta-V budget (incl. gravity/drag losses) [km/s]
g0       = 9.81e-3;  % Standard gravity [km/s^2]

ve       = Isp * g0; % Effective exhaust velocity [km/s]
eps_st   = r_struct / (1 + r_struct); % Structural coefficient m_s / (m_s + m_p)

%% 2. Case A: Single-Stage-to-Orbit (SSTO) Feasibility Check
R_ssto        = exp(dV_total / ve);
denom_ssto    = 1 + r_struct * (1 - R_ssto);
dV_ssto_limit = ve * log(1 + 1 / r_struct); % Asymptotic Delta-V limit (m_pay -> 0)

fprintf('=== 1. SINGLE-STAGE-TO-ORBIT (SSTO) ASSESSMENT ===\n');
fprintf('Exhaust velocity (ve):     %.4f km/s (eps_struct = %.4f)\n', ve, eps_st);
fprintf('Required mass ratio (R):   %.3f (Max structural R_max = %.3f)\n', R_ssto, 1 + 1/r_struct);
fprintf('SSTO asymptotic dV limit:  %.3f km/s (Mission requires %.3f km/s)\n', dV_ssto_limit, dV_total);

if denom_ssto <= 0
    mp_ssto = 0;
    fprintf('Feasibility:               INFEASIBLE (structural limit exceeded)\n\n');
else
    mp_ssto = m_pay * (R_ssto - 1) / denom_ssto;
    fprintf('Feasibility:               FEASIBLE (m_p = %.1f kg)\n\n', mp_ssto);
end

%% 3. Case B: Optimal 2-Stage Launch Vehicle (Equal Delta-V Split)
% For identical Isp and structural ratio across stages, equal dV/stage is optimal.
[glow_2, mp_st_2, ms_st_2, lambda_2] = size_n_stage_rocket(m_pay, dV_total, ve, r_struct, 2);

mp_total_2 = sum(mp_st_2);
ms_total_2 = sum(ms_st_2);
p1_pct     = 100 * mp_st_2(1) / mp_total_2;
p2_pct     = 100 * mp_st_2(2) / mp_total_2;

fprintf('=== 2. OPTIMAL 2-STAGE LAUNCH VEHICLE ===\n');
fprintf('Stage Delta-V / Lambda:    %.3f km/s per stage | lambda = %.4f\n', dV_total / 2, lambda_2);
fprintf('Stage 1 Propellant / Str:  %10.1f kg (%5.2f%%) | %8.1f kg\n', mp_st_2(1), p1_pct, ms_st_2(1));
fprintf('Stage 2 Propellant / Str:  %10.1f kg (%5.2f%%) | %8.1f kg\n', mp_st_2(2), p2_pct, ms_st_2(2));
fprintf('Total Propellant Mass:     %10.1f kg\n', mp_total_2);
fprintf('Total Structural Mass:     %10.1f kg\n', ms_total_2);
fprintf('Gross Lift-Off Weight:     %10.1f kg (Payload fraction = %.2f%%)\n\n', ...
        glow_2, 100 * m_pay / glow_2);

%% 4. Parametric Trade-Off: N = 2 to 5 Identical Stages
N_vec      = 2:5;
glow_vec   = zeros(size(N_vec));
pay_frac   = zeros(size(N_vec));

fprintf('=== 3. STAGING TRADE-OFF (N = 2..5 STAGES) ===\n');
for k = 1:numel(N_vec)
    [glow_vec(k), ~, ~, ~] = size_n_stage_rocket(m_pay, dV_total, ve, r_struct, N_vec(k));
    pay_frac(k) = 100 * m_pay / glow_vec(k);
    fprintf('N = %d stages -> GLOW = %10.1f kg | Payload Fraction = %.2f%%\n', ...
            N_vec(k), glow_vec(k), pay_frac(k));
end

%% 5. Visualization: Staging Trade-Off & 2-Stage Mass Breakdown
fig = figure('Color', 'w', 'Position', [80, 100, 1140, 480]);

% Left panel: GLOW and Payload Fraction vs. Number of Stages
subplot(1, 2, 1);
yyaxis left;
bar(N_vec, glow_vec / 1000, 0.5, 'FaceColor', [0.20 0.48 0.78]);
ylabel('Gross Lift-Off Weight, GLOW [metric tons]');
ylim([0, max(glow_vec / 1000) * 1.25]);

yyaxis right;
plot(N_vec, pay_frac, 'r-o', 'LineWidth', 2.0, 'MarkerSize', 7, 'MarkerFaceColor', 'r');
ylabel('Payload Mass Fraction (m_{pay} / GLOW) [%]');
ylim([0, max(pay_frac) * 1.3]);

xlabel('Number of Identical Stages (N)');
xticks(N_vec);
title('Staging Trade-Off (SSTO Infeasible for \DeltaV = 9.402 km/s)');
grid on;
legend('GLOW [t]', 'Payload Fraction [%]', 'Location', 'north');

% Right panel: 2-Stage Mass Budget Breakdown
subplot(1, 2, 2);
stage_masses = [mp_st_2(1), ms_st_2(1), 0;
                mp_st_2(2), ms_st_2(2), m_pay] / 1000; % [metric tons]
b = bar(stage_masses, 'stacked');
b(1).FaceColor = [0.85 0.35 0.15]; % Propellant
b(2).FaceColor = [0.45 0.50 0.55]; % Structure
b(3).FaceColor = [0.15 0.65 0.35]; % Payload

set(gca, 'XTickLabel', {'Stage 1 (Booster)', 'Stage 2 (Upper Stage)'});
ylabel('Stage Mass [metric tons]');
title(sprintf('2-Stage Mass Breakdown (Total GLOW = %.1f t)', glow_2 / 1000));
grid on;
legend('Propellant (m_p)', 'Dry Structure (m_s)', 'Payload (2.7 t)', 'Location', 'northeast');

out_dir = fileparts(mfilename('fullpath'));
if isempty(out_dir), out_dir = pwd; end
exportgraphics(fig, fullfile(out_dir, 'ex09_multistage_rocket_sizing.png'), 'Resolution', 200);

%% Local Helper Function
function [glow, mp_stages, ms_stages, lambda_st] = size_n_stage_rocket(m_pay, dV_tot, ve, r_s, N)
    dV_st     = dV_tot / N;
    R_st      = exp(dV_st / ve);
    lambda_st = (1 / R_st) - r_s * (1 - 1 / R_st);

    if lambda_st <= 0
        error('Configuration infeasible for N = %d stages (lambda <= 0).', N);
    end

    mp_stages = zeros(1, N);
    ms_stages = zeros(1, N);
    m_upper   = m_pay;

    % Size from upper stage (N) down to booster (1)
    for idx = N:-1:1
        m0_i           = m_upper / lambda_st;
        mp_stages(idx) = m0_i * (1 - 1 / R_st);
        ms_stages(idx) = r_s * mp_stages(idx);
        m_upper        = m0_i;
    end
    glow = m_upper;
end