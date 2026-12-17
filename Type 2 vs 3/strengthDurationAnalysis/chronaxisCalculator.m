totalLength = 50;
resolution = 0.1;
stimLength = 30;

options = odeset('RelTol', 1e-2, 'AbsTol', 1e-4, 'MaxStep', 1e-2);

chronaxieValues = zeros(1, 3);
rheobaseValues = [0 2.3 3.3];

for type = 2:3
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

            switch type
                case 2
                    [Tx1, X1] = ode45(@(t, y) hh1(t, y, -target_strength, mid), [0 totalLength], [0.0026, 0.0529, 0.3177, 0.596], options);
                case 3
                    [Tx1, X1] = ode45(@(t, y) hh2(t, y, -target_strength, mid), [0 totalLength], [0.0026, 0.0529, 0.3177, 0.596], options);
            end


        figure(1); plot(Tx1, X1(:, 1))

                    fprintf("Type: %d\tCycleLength: %f\tStrength: %f\n", type, mid, target_strength);

        if (max(X1(:, 1)) >= 30)
            high = mid;  % Neuron fires: try shorter duration
        else
            low = mid;   % Neuron doesn't fire: try longer duration
        end
    end

    chronaxieValues(type) = (low + high) / 2;
    fprintf('Estimated Chronaxie: %.2f ms\n', chronaxieValues(type));

end