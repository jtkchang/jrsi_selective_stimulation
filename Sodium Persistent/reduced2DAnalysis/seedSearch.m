function seedSearch(g_NaL_counter)
warning off;

totalLength = 50;   % Total run time of the stimulus in milliseconds
resolution = 0.1;   % Resolution of the stimulus in milliseconds
stimLength = 30;    % Length of the stimulus in milliseconds

numOfSeeds = 20;
degree = 20; 
seeds = zeros(degree + 1, numOfSeeds);

target = 1;

trials = 0 ;
counter = 0;

g_NaL = 0.01 * g_NaL_counter;

while counter < numOfSeeds
    trials = trials + 1;
    
    % normally use 4 as the factor, but for 0.05, we're so close to
    % repetitive firing that a smaller factor is used.
    dStim = 1 * randn(stimLength / resolution + 1, 1);

    % polynomial fitting the stimulus based on dStim
    testSeed = polyfit(linspace(0, stimLength, stimLength / resolution + 1), dStim, degree);
    
    [performance, reward, l2n, allSuccess] = spatialSim_NaL(testSeed, target, ...
        stimLength, resolution, totalLength, g_NaL);
    
    if (reward == 1)
        counter = counter + 1;
        seeds(:, counter) = testSeed;
    end
    fprintf("Trial #: %d\tCounter #: %d\t Success: %d\n", trials, counter, performance);
end

save(['seeds' int2str(degree) '-00' int2str(g_NaL_counter) '.mat']);