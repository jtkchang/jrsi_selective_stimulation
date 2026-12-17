function [t1, y1, t2, y2, t3, y3, t4, y4, t5, y5, t6, y6] = systemSimAll(input_poly)

num_nodes = 21;
num_comps = 3 * num_nodes + num_nodes - 1;

initConditions = zeros(num_comps, 1);
initConditions(num_nodes + 1:2 * num_nodes) = 0.003; % initial m
initConditions(2 * num_nodes + 1:3 * num_nodes) = 0.75; % initial h

stimRes = 0.01;
stimLength = 1;

options = odeset('RelTol', 1e-4, 'AbsTol', 1e-5);

[t1, y1] = ode15s(@(t, y) crrss_diameter(t, y, 15, input_poly, ...
    stimRes, stimLength), [0 2], initConditions, options);

[t2, y2] = ode15s(@(t, y) crrss_diameter(t, y, 17, input_poly, ...
    stimRes, stimLength), [0 2], initConditions, options);

[t3, y3] = ode15s(@(t, y) crrss_diameter(t, y, 19, input_poly, ...
    stimRes, stimLength), [0 2], initConditions, options);

[t4, y4] = ode15s(@(t, y) crrss_diameter(t, y, 21, input_poly, ...
    stimRes, stimLength), [0 2], initConditions, options);

[t5, y5] = ode15s(@(t, y) crrss_diameter(t, y, 23, input_poly, ...
    stimRes, stimLength), [0 2], initConditions, options);

[t6, y6] = ode15s(@(t, y) crrss_diameter(t, y, 25, input_poly, ...
    stimRes, stimLength), [0 2], initConditions, options);

end