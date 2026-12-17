warning off;

totalLength = 50;   % Total run time of the stimulus in milliseconds
resolution = 0.1;   % Resolution of the stimulus in milliseconds
stimLength = 30;    % Length of the stimulus in milliseconds

numOfSeeds = 20;
degree = 20; 
seeds = zeros(degree + 1, numOfSeeds);

target = 2;

trials = 0 ;
counter = 0;

while counter < numOfSeeds
    trials = trials + 1;
    
    dStim = 4 * randn(stimLength / resolution + 1, 1);

    % polynomial fitting the stimulus based on dStim
    testSeed = polyfit(linspace(0, stimLength, stimLength / resolution + 1), dStim, degree);
    
    [performance, reward, l2n, allSuccess] = spatialSim(testSeed, target, ...
        stimLength, resolution, totalLength);
    
    if (reward == 1)
        counter = counter + 1;
        seeds(:, counter) = testSeed;
    end
    fprintf("Trial #: %d\tCounter #: %d\t Success: %d\n", trials, counter, performance);
end

save(['seeds' int2str(degree) '.mat']);