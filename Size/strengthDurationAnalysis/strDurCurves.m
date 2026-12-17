totalLength = 30;

num_nodes = 21;
num_comps = 3 * num_nodes + num_nodes - 1;

initConditions = zeros(num_comps, 1);
initConditions(num_nodes + 1:2 * num_nodes) = 0.003; % initial m
initConditions(2 * num_nodes + 1:3 * num_nodes) = 0.75; % initial h

stimRes = 0.01;
stimLength = 1;

options = odeset('RelTol', 1e-3, 'AbsTol', 1e-4);

strDurCurve = zeros(200, 6);
for type = 1:6
    diameter = (type - 1) * 2 + 15;

    for cycleLength_counter = 1:200
        cycleLength = cycleLength_counter / 100;
        str = 0;
        while (str <= 100)
            [t1, y1] = ode15s(@(t, y) crrss_diameter(t, y, diameter, str, ...
                cycleLength), [0 2], initConditions, options);

            subplot(2, 1, 2); plot(t1, y1);
            drawnow;

            fprintf("Type: %d\tCycleLength: %f\tStrength: %f\n", type, cycleLength, str);

            if (max(y1(:, 21)) >= 30)
                strDurCurve(cycleLength_counter, type) = str;
                break;
            end
            str = str + 0.01;
        end
    end
end

figure; plot(strDurCurve);