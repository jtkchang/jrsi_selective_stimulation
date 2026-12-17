warning off;

numOfSeeds = 10;
degree = 10;
seeds = zeros(degree + 1, numOfSeeds);

trials = 0;
counter = 1;

diameter1 = 17;
diameter2 = 19;

while counter < numOfSeeds
    trials = trials + 1;
    if (mod(trials, 1000) == 0)
        fprintf("Trial #: %d\n", trials);
    end

    num_nodes = 21;
    num_comps = 3 * num_nodes + num_nodes - 1;

    % Order goes nodes, ms, hs, internodes
    initConditions = zeros(num_comps, 1);
    initConditions(num_nodes + 1:2 * num_nodes) = 0.003; % initial m
    initConditions(2 * num_nodes + 1:3 * num_nodes) = 0.75; % initial h

    stimRes = 0.01;
    stimLength = 1;

    % test seed
    dStim = 0.5 * randn(floor(stimLength / stimRes), 1);
    input_poly = polyfit(1:floor(stimLength / stimRes), dStim, degree);

    % dt = 0.02;
    % t = 0:dt:5;
    % Y = zeros(length(t), num_comps);
    % Y(1, :) = initConditions';
    %
    % for i = 2:length(t)
    %     dy = crrss_diameter(t(i), Y(i - 1, :), diameter, input_poly, stimRes, stimLength);
    %     Y(i, :) = Y(i - 1, :) + dy' * dt;
    % end

    options = odeset('RelTol', 1e-4, 'AbsTol', 1e-5);
    % [t, Y] = ode15s(@(t, y) crrss_diameter(t, y, diameter, input_poly, stimRes, stimLength), [0 5], ...
    % initConditions, options);

    [t1, Y1] = ode15s(@(t, y) crrss_diameter(t, y, 15, input_poly, ...
        stimRes, stimLength), [0 2], initConditions, options);

    [t2, Y2] = ode15s(@(t, y) crrss_diameter(t, y, 17, input_poly, ...
        stimRes, stimLength), [0 2], initConditions, options);

    [t3, Y3] = ode15s(@(t, y) crrss_diameter(t, y, 19, input_poly, ...
        stimRes, stimLength), [0 2], initConditions, options);

    [t4, Y4] = ode15s(@(t, y) crrss_diameter(t, y, 21, input_poly, ...
        stimRes, stimLength), [0 2], initConditions, options);

    [t5, Y5] = ode15s(@(t, y) crrss_diameter(t, y, 23, input_poly, ...
        stimRes, stimLength), [0 2], initConditions, options);

    [t6, Y6] = ode15s(@(t, y) crrss_diameter(t, y, 25, input_poly, ...
        stimRes, stimLength), [0 2], initConditions, options);

    success1 = 0;
    success2 = 0;

    if (max(Y1(:, 21)) > 50 && max(Y2(:, 21)) > 50)
        success1 = 1;
    end

    if (max(Y3(:, 21)) > 50 || max(Y4(:, 21)) > 50 || max(Y5(:, 21)) > 50 || max(Y6(:, 21)) > 50)
        success2 = 1;
    end

    if (success1 == 1 && success2 == 0)
        fprintf("Trial #: %d\tCounter #: %d\tSuccess 1: %d\tSuccess 2: %d\n", trials, counter, success1, success2);

        % plot(t1, Y1(:, 11));
        % hold on;
        % plot(t2, Y2(:, 11));
        % hold off;

        seeds(:, counter) = input_poly;
        counter = counter + 1;
    end

end

save(['crrssSeeds' int2str(diameter1) '-' int2str(diameter2) '-21a.mat']);