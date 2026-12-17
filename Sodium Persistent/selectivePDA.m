% Selective PDA - Testing if we can selectively stimulate one of two HH
% populations

function selectivePDA(jobID, g_NaL_counter)

rng(jobID + 1);

distortIterations = 1000;

target = 1;
degree = 20;

resolution = 0.1;
stimLength = 30;
totalLength = 50;
popSize = 10;

g_NaL = 0.01 * g_NaL_counter;

load(['seeds20-00' int2str(g_NaL_counter) '.mat'], 'seeds');

% Initializing stimuli
dStims = zeros(degree + 1, distortIterations);
dStims(:, 1) = seeds(:, 1);

% Creating storage for all the performance metrics
allPerfs = zeros(distortIterations, 1);
allRewards = zeros(distortIterations, 1);
allL2ns = zeros(distortIterations, 1);
allSuccess = zeros(distortIterations, 2);

[allPerfs(1), allRewards(1), allL2ns(1), allSuccess(1, :)] = spatialSim_NaL(...
    dStims(:, 1), target, stimLength, resolution, totalLength, g_NaL);

for counter = 1:distortIterations - 1
    fprintf('distorting %d\n', counter);
    [dStims(:, counter + 1), allPerfs(counter + 1), allRewards(counter + 1), ...
        allL2ns(counter + 1), allSuccess(counter + 1, :)] = ...
        distorting(dStims(:, counter), stimLength, resolution, totalLength, ...
        popSize, allPerfs(counter), allRewards(counter), ...
        allL2ns(counter), allSuccess(counter, :), target, degree, g_NaL);

    fprintf('performance: %f\n', allPerfs(counter + 1));
end
save(['DistortedData00' int2str(g_NaL_counter) '-' int2str(jobID) '.mat']);

end

function stimFinal = jitter(stim, stimLength, totalLength, real_locs, imag_locs, resolution, target, g_NaL)
% Calculate the intervals of real roots
intervals = [real_locs(1); diff(real_locs); 1];
intScaling = 1 + 0.25 * randn(length(intervals), 1);
nIntervals = intScaling .* intervals;
nIntervals = nIntervals * sum(intervals) / sum(nIntervals);
newLocs = [0; cumsum(nIntervals)];
newLocs(1,:) = [];
newLocs(size(newLocs,1),:) = [];

% Combine the new real roots with the complex roots
new_r = [newLocs; imag_locs];
% Find the polynomial with the corresponding new roots
new_der = poly(new_r);
% Take the integral of the derivative
new_p = polyint(new_der);

% Shift the polynomial so that intergral is zero
c = diff(polyval(polyint(new_p),[0 stimLength]))/stimLength;
new_p(size(new_p, 2)) = new_p(size(new_p, 2)) - c;

% Find the scaling factor that matches the L^2 norm with that of the parent stimulus
%stim_sq = conv(stim, stim);
L_2_old = trapz(0:0.01:stimLength, polyval(stim, 0:0.01:stimLength).^2);
L_2_new = trapz(0:0.01:stimLength, polyval(new_p, 0:0.01:stimLength).^2);
alpha = sqrt(L_2_old/L_2_new);
new_p_temp = alpha * new_p;

[~, reward, ~, success] = spatialSim_NaL(new_p_temp, target, ...
    stimLength, resolution, totalLength, g_NaL);
if ((target == 1 && success(1) == 1 && success(2) == 0) || ...
        (target == 2 && success(1) == 0 && success(2) == 1))
    reward = 1;
end

if (reward == 1)
    weight = 1;
    while (reward == 1)
        weight = weight - 0.01;
        new_p_temp = weight * alpha * new_p;
        
%         hold on; 
%         plot(polyval(new_p_temp, linspace(0, stimLength, stimLength / resolution + 1)), 'r');
%         hold off;

        [~, reward, ~, success] = spatialSim_NaL(new_p_temp, target, ...
            stimLength, resolution, totalLength, g_NaL);
        [weight, success]
    end
    weight = weight + 0.01;
    new_p_temp = weight * alpha * new_p;
end

stimFinal = new_p_temp;
end

function [bestStim, bestPerf, bestReward, bestL2ns, bestSuccess] = distorting( ...
    bestStim, sLength, res, tLength, popSize, bestPerf, bestReward, ...
    bestL2ns, bestSuccess, target, degree, g_NaL)
% Calculating the L2-norm of the starting seed stimulation as a
% benchmark for the distortions.  Only used when scaling down
% threshold = trapz(linspace(res, tLength, tLength / res), stim .^ 2)

popPerf = zeros(popSize, 1);
popReward = zeros(popSize, 1);
popL2ns = zeros(popSize, 1);
popSuccess = zeros(popSize, 2);

allStims = zeros(degree + 1, popSize);

% Setting up the polynomial calculations by calculating the derivative
% roots
% Calculate the 1st order derivative of stimulus
p_der = polyder(bestStim);

% Calculate the root of derivative
root_der = roots(p_der);

% Store roots and separating real and complex roots.
[locs, i] = sort(root_der);
real_locs = zeros(0,1);
real_i = zeros(0,1);
imag_locs = zeros(0,1);
imag_i = zeros(0,1);

for j = 1:size(locs, 1)
    if imag(locs(j)) == 0
        real_locs(size(real_locs,1) + 1, 1) =  locs(j);
        real_i(size(real_i,1) + 1, 1) =  i(j);
    else
        imag_locs(size(imag_locs,1) + 1, 1) =  locs(j);
        imag_i(size(imag_i,1) + 1, 1) =  i(j);
    end
end

% Looping through popSize distortions
for population = 1:popSize
    allStims(:, population) = jitter(bestStim, sLength, tLength, real_locs, ...
        imag_locs, res, target, g_NaL)';

    [popPerf(population), popReward(population), popL2ns(population), ...
        popSuccess(population, :)] = spatialSim_NaL(allStims(:, population), ...
        target, sLength, res, tLength, g_NaL);
    fprintf('\t distortion #%d\treward: %d\tl2n: %f\tperformance: %f\n', ...
        population, popReward(population), popL2ns(population), ...
        popPerf(population));
end

[x, i] = max(popPerf);
if (x > bestPerf)
    bestStim = allStims(:, i);
    bestPerf = x;
    bestReward = popReward(i);
    bestL2ns = popL2ns(i);
    bestSuccess = popSuccess(i, :);
end

end