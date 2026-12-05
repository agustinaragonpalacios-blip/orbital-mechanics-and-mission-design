function [dV, r_node, v_r, v_t] = nodal_plane_change(r_p, r_a, inc_deg, theta_deg, mu)
% NODAL_PLANE_CHANGE Computes pure plane-change Delta-V at a nodal crossing
% of an elliptical orbit defined by perigee r_p and apogee r_a [km].
%   Rotating the orbital plane around the line of nodes preserves the radial
%   velocity v_r and rotates only the transverse component v_t by inc_deg:
%     dV = 2 * v_t * sin(inc_deg / 2).

    a      = (r_p + r_a) / 2;
    e      = (r_a - r_p) / (r_a + r_p);
    p      = a * (1 - e^2);
    h      = sqrt(mu * p);

    r_node = p ./ (1 + e .* cosd(theta_deg));
    v_r    = (mu / h) * e .* sind(theta_deg);
    v_t    = (mu / h) * (1 + e .* cosd(theta_deg));
    dV     = 2 .* v_t .* sind(inc_deg / 2);
end