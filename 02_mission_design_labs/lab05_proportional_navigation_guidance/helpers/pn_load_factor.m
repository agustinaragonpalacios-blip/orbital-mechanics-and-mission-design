function n_g = pn_load_factor(x, V_T, V_M, N_nav, g0, gammaT1, xT1)
% PN_LOAD_FACTOR Computes signed missile normal load factor n_M(t) [g]
% from the current PN engagement state vector x = [r; gamma_M; lambda; x_T].
%   Negative values correspond to upward (CCW) lateral acceleration under
%   the clockwise angle convention relative to the initial LOS.

    r       = x(1);
    gamma_M = x(2);
    lambda  = x(3);
    x_T     = x(4);

    gamma_T     = gammaT1 - atan(0.2 * (x_T - xT1));
    lambda_dot  = (V_T * sin(gamma_T - lambda) - V_M * sin(gamma_M - lambda)) / r;
    gamma_M_dot = N_nav * lambda_dot;

    n_g = (V_M * gamma_M_dot) / g0;
end