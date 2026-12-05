function dt = time_of_flight_kepler(f1, f2, a, e, mu)
% TIME_OF_FLIGHT_KEPLER Computes forward elapsed time [s] between two true
% anomalies f1 and f2 [rad] on an elliptical orbit (a, e) via Kepler's eq.

    E1 = 2 * atan2(sqrt(1 - e) * sin(f1 / 2), sqrt(1 + e) * cos(f1 / 2));
    E2 = 2 * atan2(sqrt(1 - e) * sin(f2 / 2), sqrt(1 + e) * cos(f2 / 2));

    E1 = mod(E1, 2*pi);
    E2 = mod(E2, 2*pi);

    M1 = E1 - e * sin(E1);
    M2 = E2 - e * sin(E2);

    if M2 < M1
        M2 = M2 + 2*pi;
    end

    n  = sqrt(mu / a^3);
    dt = (M2 - M1) / n;
end