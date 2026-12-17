totalLength = 30;

num_nodes = 21;
num_comps = 3 * num_nodes + num_nodes - 1;

initConditions = zeros(num_comps, 1);
initConditions(num_nodes + 1:2 * num_nodes) = 0.003; % initial m
initConditions(2 * num_nodes + 1:3 * num_nodes) = 0.75; % initial h

stimRes = 0.01;
stimLength = 1;

options = odeset('RelTol', 1e-3, 'AbsTol', 1e-4);

chronaxieValues = zeros(1, 6);
rheobaseValues = [0.78	0.74	0.72	0.7	0.69	0.68];

for type = 1:6
    diameter = (type - 1) * 2 + 15;

    % Inputs
    rheobase = rheobaseValues(type);  % Replace with your known rheobase value

    % Binary search parameters
    target_strength = 2 * rheobase;
    tol = 0.00001;  % Tolerance for convergence
    low = 0;   % Minimum duration to search
    high = 100;   % Maximum duration to search

    % Binary search loop
    while (high - low) > tol
        mid = (low + high) / 2;

            [t1, y1] = ode15s(@(t, y) crrss_diameter(t, y, diameter, target_strength, ...
                mid), [0 2], initConditions, options);

        figure(1); plot(Tx1, X1(:, 1))
            fprintf("Type: %d\tCycleLength: %f\tStrength: %f\n", type, mid, target_strength);

        if (max(y1(:, 21)) >= 30)

            high = mid;  % Neuron fires: try shorter duration
        else
            low = mid;   % Neuron doesn't fire: try longer duration
        end
    end

    chronaxieValues(type) = (low + high) / 2;
    fprintf('Estimated Chronaxie: %.2f ms\n', chronaxieValues(type));

end