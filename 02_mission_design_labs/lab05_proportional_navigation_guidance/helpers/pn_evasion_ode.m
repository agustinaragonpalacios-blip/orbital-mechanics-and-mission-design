function dx = pn_evasion_ode(~, x, V_T, V_M, N_nav, gammaT1, xT1)
% PN_EVASION_ODE Equations of motion for 2D Proportional Navigation (PN)
% engagement against a target executing a parabolic evasive maneuver:
%   y_T(x_T) = y_T1 + 0.1 * (x_T - x_T1)^2
%
% State vector x = [r; gamma_M; lambda; x_T]:
%   r       : Missile-target relative range [m]
%   gamma_M : Missile velocity angle measured clockwise from initial LOS [rad]
%   lambda  : Line-of-Sight (LOS) rotation clockwise from initial LOS [rad]
%   x_T     : Target downrange X-coordinate [m]

    r       = x(1);
    gamma_M = x(2);
    lambda  = x(3);
    x_T     = x(4);

    % Target flight-path angle decreases (turns CCW/upward) along the parabola
    gamma_T    = gammaT1 - atan(0.2 * (x_T - xT1));
    lambda_dot = (V_T * sin(gamma_T - lambda) - V_M * sin(gamma_M - lambda)) / r;

    dx    = zeros(4, 1);
    dx(1) = V_T * cos(gamma_T - lambda) - V_M * cos(gamma_M - lambda);
    dx(2) = N_nav * lambda_dot;                             % PN guidance law
    dx(3) = lambda_dot;
    dx(4) = V_T / sqrt(1 + 0.04 * (x_T - xT1)^2);           % Constant target speed
end