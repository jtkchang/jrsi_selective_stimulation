figure(1);

g_NaL_counter = 2;

totalLength = 50;
resolution = 0.1;
stimLength = 30;

l2ns = zeros(1, 10);
trimLength = zeros(1, 10);

options = odeset('RelTol', 1e-2, 'AbsTol', 1e-4, 'MaxStep', 1e-2);

for seedIndex = 1:20
    load(['DistortedData00' int2str(g_NaL_counter) '-' int2str(seedIndex) '.mat']);

    for stimIndex = stimLength / resolution:-1:0
        [~, reward, ~, success] = spatialSim_NaL(dStims(:, end), target, ...
            stimIndex * resolution, resolution, totalLength, g_NaL_counter * 0.01);

        zt = 0:resolution:stimIndex * resolution;
        ztAll = 0:resolution:totalLength;
        finalStim = zeros(size(ztAll));
        finalStim(1:stimIndex + 1) = polyval(dStims(:, end), zt);

        fprintf('Seed: %d\tStimIndex: %f\n', seedIndex, stimIndex);

        if (~success)
            trimLength(seedIndex) = stimIndex + 0.01;
            break;
        end
    end

    l2ns(seedIndex) = trapz(ztAll, finalStim .^ 2);
end