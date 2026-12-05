function [dV_tot, dV1, dV2] = gto_combined_dv(i1_deg, i_tot_deg, v_leo, v_gto_p, v_gto_a, v_geo)
% GTO_COMBINED_DV Evaluates total Delta-V [km/s] for a 2-impulse LEO->GTO->GEO
% transfer combining an inclination split i1_deg at perigee and
% (i_tot_deg - i1_deg) at apogee via the vector law of cosines.
%   Supports scalar or vector input for i1_deg [deg].

    i2_deg = i_tot_deg - i1_deg;

    dV1    = sqrt(v_leo^2 + v_gto_p^2 - 2 * v_leo * v_gto_p .* cosd(i1_deg));
    dV2    = sqrt(v_geo^2 + v_gto_a^2 - 2 * v_geo * v_gto_a .* cosd(i2_deg));
    dV_tot = dV1 + dV2;
end