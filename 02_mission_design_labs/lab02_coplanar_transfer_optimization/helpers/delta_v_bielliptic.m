function [dV_tot, dV1, dV2, dV3] = delta_v_bielliptic(rg, r1, rp2, h2, mu)
% DELTA_V_BIELLIPTIC Total Delta-V for a 3-impulse coplanar bi-elliptic
% transfer from circular orbit (r1, point E) to target elliptical orbit
% (perigee rp2, angular momentum h2, point D) via intermediate apsis rg (G).
%   Supports scalar or vector input for rg [km].

    h_EG = sqrt(2 * mu * (r1 .* rg) ./ (r1 + rg));
    h_GD = sqrt(2 * mu * (rp2 .* rg) ./ (rp2 + rg));

    v1 = sqrt(mu / r1);

    dV1    = abs(h_EG ./ r1 - v1);
    dV2    = abs(h_GD ./ rg - h_EG ./ rg);
    dV3    = abs(h2 / rp2 - h_GD ./ rp2);
    dV_tot = dV1 + dV2 + dV3;
end