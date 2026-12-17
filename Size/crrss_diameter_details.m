function [dY, Im, IaL, IaR, V_e, ImNa, ImL] = crrss_diameter_details2(t, Y, diameter, input_poly, stimRes, stimStart, stimLength)

num_nodes = 21;
nodes = Y(1:num_nodes);
ms    = Y(num_nodes + 1:2 * num_nodes);
hs    = Y(2 * num_nodes + 1:3 * num_nodes);
internodes = Y(3 * num_nodes + 1:end);

Im = zeros(21, 1);
IaL = zeros(41, 1);
IaR = zeros(41, 1);
ImNa = zeros(21, 1); 
ImL = zeros(21, 1);

% parameters
l_n = 1.5e-4;           % node length [cm]
D = diameter / 10000;   % fiber diameter with myelin sheath [cm]
N_layers = 20e4 * D;    % represents internodal myelin sheath
g_Na = 1445;            % sodium channel conductivity [mS/cm^2]
g_l = 128;              % leak channel conductivity [mS/cm^2]
V_Na = 115;             % Nernst potential for sodium channels [mV]
V_l = -0.01;            % Nernst potential for leakage channels [mV]
r = 0.055;              % specific resistivity [kOhm*cm]
c = 0.6;                % specific capacity [muF/cm^2]
g = 1;                  % internodal membrane conductivity [mS/cm^2]
k = 1;                  % 37?C  k=3^(0.1*T-3.7)

l_in  = 100 * D;
C_in  = l_in * (0.64*D)*pi * c / N_layers;
C_n   = l_n * (0.64*D)*pi * c;
R_in  = 4*r * l_in /((0.64*D)^2*pi);
R_n   = 4*r * l_n /((0.64*D)^2*pi);
g_m   = l_in * (0.64*D)*pi * g / N_layers;
gNa_n = l_n * (0.64*D)*pi * g_Na;
gl_n  = l_n * (0.64*D)*pi * g_l;

rho = 3500000;
I = 0;
if (t >= stimStart && t <= stimLength)
    I = polyval(input_poly, t / stimRes);
end
ye = 1000;

% set up geometries
num_segs = num_nodes + num_nodes - 1;     % including nodes and internodes
x_node    = (1:num_segs) / 2 - 10.5;
x_locs    = x_node * (l_n + l_in) * 1000000 / 100;

% calculate the propagation of the electric field to each location
V_e = rho * I ./ (4 * pi * sqrt(x_locs .^ 2 + ye .^ 2));

dNodes = zeros(num_nodes, 1);
dm = zeros(num_nodes, 1);
dh = zeros(num_nodes, 1);
dInternodes = zeros(num_nodes - 1, 1);

% nodes
for i = 1:num_nodes
    alpha_m = (97 + 0.363 * nodes(i)) / (1 + exp((31 - nodes(i)) / 5.3));
    beta_m = alpha_m / exp((nodes(i) - 23.8) / 4.17);
    beta_h = 15.6 / (1 + exp((24 - nodes(i)) / 10));
    alpha_h = beta_h / exp((nodes(i) - 5.5) / 5);

    dNodes(i) = (-(gNa_n * ms(i) ^ 2 * hs(i) * (nodes(i) - V_Na) ...
        + gl_n * (nodes(i) - V_l))) / C_n;
    Im(2 * i - 1) = (-(gNa_n * ms(i) ^ 2 * hs(i) * (nodes(i) - V_Na) ...
        + gl_n * (nodes(i) - V_l)));
    ImNa(2 * i - 1) = -gNa_n * ms(i) ^ 2 * hs(i) * (nodes(i) - V_Na);
    ImL(2 * i - 1) = -gl_n * (nodes(i) - V_l);

    if (i ~= 1)
        dNodes(i) = dNodes(i) + (2 * (internodes(i - 1) - nodes(i)) / (R_in + R_n) ...
            + 2 * (V_e(2 * i - 2) - V_e(2 * i - 1)) / (R_in + R_n)) / C_n;
        IaL(2 * i - 1) = (2 * (internodes(i - 1) - nodes(i)) / (R_in + R_n) ...
            + 2 * (V_e(2 * i - 2) - V_e(2 * i - 1)) / (R_in + R_n));
    end

    if (i ~= num_nodes)
        dNodes(i) = dNodes(i) + (2 * (internodes(i) - nodes(i)) / (R_in + R_n) ...
            + 2 * (V_e(2 * i) - V_e(2 * i - 1)) / (R_in + R_n)) / C_n;
        IaR(2 * i - 1) = (2 * (internodes(i) - nodes(i)) / (R_in + R_n) ...
            + 2 * (V_e(2 * i) - V_e(2 * i - 1)) / (R_in + R_n));

        dInternodes(i) = (-g_m * internodes(i) ...
            + 2*(nodes(i) - internodes(i)) / (R_in + R_n) ...
            + 2*(nodes(i + 1) - internodes(i)) / (R_in + R_n) ...
            + 2*(V_e(2 * i - 1) - V_e(2 * i)) / (R_in + R_n) ...
            + 2*(V_e(2 * i + 1) - V_e(2 * i)) / (R_in + R_n) ) / C_in;
        Im(2 * i) = (-g_m * internodes(i));
        IaL(2 * i) = (2*(nodes(i) - internodes(i)) / (R_in + R_n) ...
            + 2*(V_e(2 * i - 1) - V_e(2 * i)) / (R_in + R_n) );
        IaR(2 * i) = (2*(nodes(i + 1) - internodes(i)) / (R_in + R_n) ...
            + 2*(V_e(2 * i + 1) - V_e(2 * i)) / (R_in + R_n) );

    end

    dm(i) = (-(alpha_m + beta_m) * ms(i) + alpha_m) * k;
    dh(i) = (-(alpha_h + beta_h) * hs(i) + alpha_h) * k;
end

dY = [dNodes; dm; dh; dInternodes];
end