function [sa, afe] = hazard_aecom_t01()
%HAZARD_AECOM_T01 Site hazard curve at T = 0.10 s, AECOM Addendum 2 (R5, 21 Jan 2020), Table 4-1.
%
%   [sa, afe] = hazard_aecom_t01()
%
% sa : spectral acceleration Sa(0.1 s, 5%), RotD50 (g), Vs30 = 1500 m/s
% afe: annual frequency of exceedance (1/yr); return period = 1/afe.
% Interpolate in log-log (as for the stripe return periods in the drivers).
sa  = [0.014 0.021 0.035 0.0525 0.07 0.105 0.14 0.175 0.21 0.28 0.35 0.42 0.49 0.56 0.7 ...
       1.05 1.4 1.75 2.1 2.8];
afe = [2.02 1.35 0.755 0.448 0.299 0.160 0.0994 0.0672 0.0481 0.0276 0.0176 0.0119 0.00849 ...
       0.00626 0.00367 0.00127 5.44e-4 2.67e-4 1.43e-4 4.91e-5];
end
