function [performance, reward, l2n, success] = spatialSim(input1, target, ...
    stimLength, resolution, totalLength)

inputStim = zeros(totalLength / resolution + 1, 1);
inputStim(1:stimLength / resolution + 1, 1) = polyval(input1, linspace(0, stimLength, stimLength / resolution + 1));

% Calculating l2-norm
zt = linspace(0, totalLength, totalLength / resolution + 1);
l2n = trapz(zt, inputStim .^ 2);

% Storage for all the resulting electric fields
% allResponses = zeros(501, 2);
success = zeros(1, 2);

% Calculate the resulting electric field at each of the other locations
options = odeset('RelTol', 1e-2, 'AbsTol', 1e-10, 'MaxStep', 1e-2);

[Tx1, X1] = ode45(@(t, y) phh1(t, y, input1, stimLength), [0 totalLength], ...
    [0.0026, 0.0529, 0.3177, 0.596], options);
[Tx2, X2] = ode45(@(t, y) phh2(t, y, input1, stimLength), [0 totalLength], ...
    [0.0026, 0.0529, 0.3177, 0.596], options);

% allResponses(:, 1) = interp1(Tx1, X1(:, 1), zt);
if (max(X1(:, 1)) > 20)
    success(1) = 1;
end

% allResponses(:, 2) = interp1(Tx2, X2(:, 1), zt);
if (max(X2(:, 1)) > 20)
    success(2) = 1;
end

figure(1);
subplot(2, 1, 1); plot(zt, -inputStim);
subplot(2, 1, 2); plot(Tx1, X1(:, 1)); 
hold on; plot(Tx2, X2(:, 1), 'r'); hold off;
drawnow;

reward = 0;
if ((target == 1 && success(1) == 1 && success(2) == 0) || ...
        (target == 2 && success(1) == 0 && success(2) == 1))
    reward = 1;

    [~, loc] = findpeaks(X2(:, 1), 'minpeakheight', 50);

    if (~isnan(loc))
        figure(2);
        subplot(3, 1, 1); hold on; plot(zt - Tx2(loc(1)), -inputStim);
        subplot(3, 1, 2); hold on; plot(Tx1 - Tx2(loc(1)), X1(:, 1));
        subplot(3, 1, 3); hold on; plot(Tx2 - Tx2(loc(1)), X2(:, 1));
        drawnow
    end
end

% include a penalty if nothing is firing
performance = reward * 1000 - l2n;
% fprintf('finalL2n: %f, finalReward: %f, performance: %f\n', l2n, reward, performance);