function dx = norm_hh_NaL_2d(t, x, zt, z, stimLength, g_NaL)

V = x(1); n = x(2);
a = 1.27; % factor for h-n relationship

u = 0; 
if (t <= stimLength)
    u = interp1(zt, z, t);
end

dx = zeros(2,1);
C = 1;
psi = 1;

% Assumption 1: tau_m is so small that m is instantaneously going to m_inf
am = psi * (0.1 * (25 - V)) / (exp(0.1 * (25 - V)) - 1);
bm = psi * 4 * exp(-V / 18);
minf = am / (am + bm);

% Assumption 2: that h and n are inversely related by the equation h(t) =
% 1 - a * n(t)

dx(1) = (1 / C) * (-120 * (minf^3) * (1 - a * n) * (V - 115) ...
    - 36 * (n^4) * (V + 12) - 0.3 * (V - 10.613) - u - g_NaL * (V - 115));  % unistable

an = psi * (0.01 * (10 - V)) / (exp(0.1 * (10 - V)) - 1);
bn = psi * 0.125 * exp(-V / 80);

dx(2) = -(an + bn) * n + an;
