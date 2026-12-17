% This script is used to calculate the robustness of the final stimulus at
% varying noise levels.

% Load up the best selective stimulus
% load ('DistortedData001-5.mat');
% load ('DistortedData002-7.mat');
% load(['DistortedData003-3.mat']);
% load(['DistortedData004-11.mat']);
load('DistortedData005-10.mat');

[uniqueCols, ~, uniqueIdx] = unique(dStims', 'rows', 'stable');
uniqueCols = uniqueCols';

% Initial conditions for different sodium persistent channel conductances
init_no_nal = [0.0036    0.0530    0.3177    0.5960];
init_nal5   = [3.5571    0.0797    0.3730    0.4690];
init_nal4   = [2.9973    0.0749    0.3645    0.4890];
init_nal3   = [2.3838    0.0698    0.3547    0.5111];
init_nal2   = [1.6942    0.0645    0.3439    0.5359];
init_nal1   = [0.9116    0.0589    0.3317    0.5638];

options = odeset('RelTol', 1e-2, 'AbsTol', 1e-4, 'MaxStep', 1e-2);

for stim_idx = 1:9

    % We'll try 100 different noise profiles from 0 mV to 0.1 mV
    noiseProfiles = zeros(100, 1);
    allNoisesL2n = zeros(100, 100);

    stim = polyval(uniqueCols(:, stim_idx), linspace(0, stimLength, stimLength / resolution + 1));
    numSuccess = zeros(100, 6);

    % Loop for noise profile testing
    for noiseAmpCounter = 1:100
        noiseAmp = noiseAmpCounter / 1000;

        % Repeat each noise profile 100 times
        for noiseIter = 1:100
            zt = linspace(0, stimLength, stimLength / resolution + 1);
            stimNoise = noiseAmp * randn(stimLength / resolution + 1, 1);
            [Tx0, X0] = ode45(@(t, y) hh_NaL_notP(t, y, zt, stim + stimNoise', stimLength, 0), ...
                [0 totalLength], init_no_nal, options);
            [Tx1, X1] = ode45(@(t, y) hh_NaL_notP(t, y, zt, stim + stimNoise', stimLength, 0.01), ...
                [0 totalLength], init_nal1, options);
            [Tx2, X2] = ode45(@(t, y) hh_NaL_notP(t, y, zt, stim + stimNoise', stimLength, 0.02), ...
                [0 totalLength], init_nal2, options);
            [Tx3, X3] = ode45(@(t, y) hh_NaL_notP(t, y, zt, stim + stimNoise', stimLength, 0.03), ...
                [0 totalLength], init_nal3, options);
            [Tx4, X4] = ode45(@(t, y) hh_NaL_notP(t, y, zt, stim + stimNoise', stimLength, 0.04), ...
                [0 totalLength], init_nal4, options);
            [Tx5, X5] = ode45(@(t, y) hh_NaL_notP(t, y, zt, stim + stimNoise', stimLength, 0.05), ...
                [0 totalLength], init_nal5, options);

            if (max(X0(:, 1)) > 20)
                numSuccess(noiseAmpCounter, 1) = numSuccess(noiseAmpCounter, 1) + 1;
            end

            if (max(X1(:, 1)) > 20)
                numSuccess(noiseAmpCounter, 2) = numSuccess(noiseAmpCounter, 2) + 1;
            end

            if (max(X2(:, 1)) > 20)
                numSuccess(noiseAmpCounter, 3) = numSuccess(noiseAmpCounter, 3) + 1;
            end

            if (max(X3(:, 1)) > 20)
                numSuccess(noiseAmpCounter, 4) = numSuccess(noiseAmpCounter, 4) + 1;
            end

            if (max(X4(:, 1)) > 20)
                numSuccess(noiseAmpCounter, 5) = numSuccess(noiseAmpCounter, 5) + 1;
            end

            if (max(X5(:, 1)) > 20)
                numSuccess(noiseAmpCounter, 6) = numSuccess(noiseAmpCounter, 6) + 1;
            end

            allNoisesL2n(noiseAmpCounter, noiseIter) = trapz(zt, (stim + stimNoise') .^ 2);
            fprintf("tNoise: %f\tnoiseAmpCounter: %d\n", noiseAmp, noiseIter);
        end

        % fprintf("tNoise: %f\tSuccess Rate: %d\n", noiseAmp, numSuccess(noiseAmpCounter, :));
        % noiseProfiles(noiseAmpCounter) = numSuccess;

        % if (numSuccess == 0)
        % break;
        % end

    end
    save(['robustness_' int2str(stim_idx) '.mat'])
end