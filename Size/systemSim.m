function [t1, y1, t2, y2] = systemSim(input_poly, diameter1, diameter2)

num_nodes = 21;
num_comps = 3 * num_nodes + num_nodes - 1;

initConditions = zeros(num_comps, 1);
initConditions(num_nodes + 1:2 * num_nodes) = 0.003; % initial m
initConditions(2 * num_nodes + 1:3 * num_nodes) = 0.75; % initial h

stimRes = 0.01;
stimLength = 1;

options = odeset('RelTol', 1e-4, 'AbsTol', 1e-5);

[t1, y1] = ode15s(@(t, y) crrss_diameter(t, y, diameter1, input_poly, ...
    stimRes, stimLength), [0 2], initConditions, options);

[t2, y2] = ode15s(@(t, y) crrss_diameter(t, y, diameter2, input_poly, ...
    stimRes, stimLength), [0 2], initConditions, options);
end