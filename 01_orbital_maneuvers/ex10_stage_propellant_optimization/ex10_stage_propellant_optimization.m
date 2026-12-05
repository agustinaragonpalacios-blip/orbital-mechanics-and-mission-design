%% =========================================================================
%  EX10: TWO-STAGE PROPELLANT SPLIT OPTIMIZATION & 3-STAGE SAVINGS
%  =========================================================================
%  Part 1: Maximizes total Delta-V for a fixed total propellant mass
%          (147.6 t) by optimizing the propellant split fraction (p1, p2)
%          between Stage 1 and Stage 2 via bounded optimization (fminbnd).
%  Part 2: Quantifies propellant mass and GLOW savings when moving from an
%          optimal 2-stage to an optimal 3-stage vehicle for Delta-V = 9.402 km/s.
%  =========================================================================

clear; clc; close all;

%% 1. Propulsion & Mission Parameters
m_pay    = 2700;         % Payload mass [kg]
Isp      = 295;          % Specific impulse [s]
r_struct = 0.085;        % Structural-to-propellant ratio (m_s / m_p) [-]
g0       = 9.81e-3;      % Standard gravity [km/s^2]
ve       = Isp * g0;     % Effective exhaust velocity [km/s]

%% PART 1: Fixed-Propellant Delta-V Maximization (2-Stage Split)
m_prop_fixed = 147.6e3;  % Fixed total propellant mass [kg]

opts = optimset('Display', 'off', 'TolX', 1e-10);
[p1_opt, neg_dv_max] = fminbnd(@(x) -two_stage_dv(x, m_pay, m_prop_fixed, r_struct, ve), ...
                               0.01, 0.99, opts);

p2_opt = 1 - p1_opt;
[dV_tot_opt, dV1_opt, dV2_opt, c1_opt, c2_opt] = two_stage_dv(p1_opt, m_pay, m_prop_fixed, r_struct, ve);

fprintf('=== PART 1: OPTIMAL 2-STAGE PROPELLANT SPLIT (Fixed m_p = %.1f t) ===\n', m_prop_fixed/1000);
fprintf('Optimal Split:             p1 = %.2f%% | p2 = %.2f%%\n', p1_opt*100, p2_opt*100);
fprintf('Stage Propellant Masses:   c1 = %.2f kg | c2 = %.2f kg\n', c1_opt, c2_opt);
fprintf('Stage Delta-V Split:       dV1 = %.4f km/s | dV2 = %.4f km/s\n', dV1_opt, dV2_opt);
fprintf('Maximum Total Delta-V:     dV_total = %.4f km/s\n\n', dV_tot_opt);

%% PART 2: 2-Stage vs. 3-Stage Propellant Savings (Target Delta-V = 9.402 km/s)
dV_target = 9.402; % [km/s]

[glow_2, mp_2] = size_equal_dv_stages(m_pay, dV_target, ve, r_struct, 2);
[glow_3, mp_3] = size_equal_dv_stages(m_pay, dV_target, ve, r_struct, 3);

mp_tot_2   = sum(mp_2);
mp_tot_3   = sum(mp_3);
mp_saved   = mp_tot_2 - mp_tot_3;
pct_saved  = 100 * mp_saved / mp_tot_2;

fprintf('=== PART 2: 3-STAGE LAUNCH VEHICLE & SAVINGS VS. 2-STAGE ===\n');
fprintf('3-Stage Total Propellant:  %.1f kg (GLOW = %.1f kg)\n', mp_tot_3, glow_3);
fprintf('  Stage 1: %10.1f kg (%5.2f%%)\n', mp_3(1), 100*mp_3(1)/mp_tot_3);
fprintf('  Stage 2: %10.1f kg (%5.2f%%)\n', mp_3(2), 100*mp_3(2)/mp_tot_3);
fprintf('  Stage 3: %10.1f kg (%5.2f%%)\n', mp_3(3), 100*mp_3(3)/mp_tot_3);
fprintf('Propellant Saved vs. 2-St: %.1f kg (%.2f%% reduction)\n', mp_saved, pct_saved);

%% 3. Visualization: Delta-V Optimization Curve & 2-Stage vs. 3-Stage Comparison
p1_grid = linspace(0.10, 0.98, 200);
dv_grid = arrayfun(@(x) two_stage_dv(x, m_pay, m_prop_fixed, r_struct, ve), p1_grid);

fig = figure('Color', 'w', 'Position', [80, 100, 1140, 470]);

% Left panel: Delta-V vs. Stage 1 propellant fraction
subplot(1, 2, 1);
plot(p1_grid * 100, dv_grid, 'b-', 'LineWidth', 2.0); hold on;
plot(p1_opt * 100, dV_tot_opt, 'ro', 'MarkerSize', 9, 'MarkerFaceColor', 'r');
xline(p1_opt * 100, 'r--', sprintf('Optimum: p_1 = %.1f%%', p1_opt*100), ...
      'LineWidth', 1.2, 'LabelVerticalAlignment', 'bottom');
xlabel('Stage 1 Propellant Fraction, p_1 [%]');
ylabel('Total Achievable \DeltaV [km/s]');
title('2-Stage \DeltaV Optimization (Fixed Propellant = 147.6 t)');
grid on;
legend('\DeltaV_{total}(p_1)', sprintf('Max \\DeltaV = %.3f km/s', dV_tot_opt), 'Location', 'northwest');

% Right panel: 2-Stage vs. 3-Stage Propellant Mass Breakdown
subplot(1, 2, 2);
prop_mat = [mp_2(1), mp_2(2), 0;
            mp_3(1), mp_3(2), mp_3(3)] / 1000; % [metric tons]
b = bar(prop_mat, 'stacked');
b(1).FaceColor = [0.85 0.35 0.15];
b(2).FaceColor = [0.20 0.50 0.80];
b(3).FaceColor = [0.20 0.70 0.40];

set(gca, 'XTickLabel', {'2-Stage Vehicle', '3-Stage Vehicle'});
ylabel('Total Propellant Mass [metric tons]');
title(sprintf('2-Stage vs. 3-Stage Propellant Savings (-%.1f%%)', pct_saved));
grid on;
legend('Stage 1 Propellant', 'Stage 2 Propellant', 'Stage 3 Propellant', 'Location', 'northeast');

text(2, mp_tot_3/1000 + 6, sprintf('-%.1f t\n(-%.1f%%)', mp_saved/1000, pct_saved), ...
     'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', [0.1 0.5 0.2]);
ylim([0, mp_tot_2/1000 * 1.18]);

out_dir = fileparts(mfilename('fullpath'));
if isempty(out_dir), out_dir = pwd; end
exportgraphics(fig, fullfile(out_dir, 'ex10_stage_propellant_optimization.png'), 'Resolution', 200);

%% Local Helper Functions
function [dV_tot, dV1, dV2, c1, c2] = two_stage_dv(p1, m_pay, m_c, r_s, ve)
    c1 = p1 * m_c;
    c2 = (1 - p1) * m_c;
    s1 = r_s * c1;
    s2 = r_s * c2;

    M0_1 = m_pay + c1 + s1 + c2 + s2;
    Mf_1 = M0_1 - c1;
    dV1  = ve * log(M0_1 / Mf_1);

    M0_2 = m_pay + c2 + s2;
    Mf_2 = M0_2 - c2;
    dV2  = ve * log(M0_2 / Mf_2);

    dV_tot = dV1 + dV2;
end

function [glow, mp_stages] = size_equal_dv_stages(m_pay, dV_tot, ve, r_s, N)
    R_st      = exp((dV_tot / N) / ve);
    lambda_st = (1 / R_st) - r_s * (1 - 1 / R_st);
    mp_stages = zeros(1, N);
    m_upper   = m_pay;

    for k = N:-1:1
        m0_k         = m_upper / lambda_st;
        mp_stages(k) = m0_k * (1 - 1 / R_st);
        m_upper      = m0_k;
    end
    glow = m_upper;
end