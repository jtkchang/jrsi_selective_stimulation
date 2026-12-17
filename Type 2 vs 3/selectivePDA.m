%% selectivePDA.m
% SELECTIVEPDA      Find selective stimulation for type 2 or type 3
% Hodgkin-Huxley populations.
% 
% This function runs an iterative distortion procedure on a poynomial
% stimulus to attempt selective activation of a target population.
% It perturbs the stimulus, evaluates performance via spatialSim, and
% keeps the best-performing stimulus across iterations.
%
% Usage: 
%   selectivePDA(jobID)
% 
% Inputs: 
%   jobID   Scalar interger used to seed RNG for reproducibility
%
% Outputs:
%   Saves a MAT-file named "DistortedData<jobId>.mat" containing the
%   workspace variables produced during the iterative search.
%
% Notes:
%   - Requires 'seeds20.mat' with initial seeds variable 'seeds'.  Run
%   seedSearch.m if file does not exist.
%   - Uses auxillary functions: spatialSim, jitter, and distorting.
%   - Tuning parameters appear as local variables below.
%
% Author: Joshua Chang
% Date of latest modifications: February 10, 2026

function selectivePDA(jobID)

%% Initialization
rng(jobID + 1);             % reproducible randomness per jobID

% Algorithm parameters 
distortIterations = 1000;   % number of distortion iterations
popSize = 10;               % population size of distortions per iteration
degree = 20;                % degree of polynomial stimulus
resolution = 0.1;           % time resolution for stimulations (ms)
stimLength = 30;            % stimulus duration (ms) 
totalLength = 50;           % total stimulation time (ms)

% Type 2 is represented by target == 1, Type 3 with target == 2
target = 2;                 % which population to selectively stimulate (1 or 2)

% Load initial polynomial seeds from seedSearch.m
load('seeds20.mat', 'seeds');

%% Preparing stimulus storage and metrics
% dStims: columns are polynomial coefficient vectors for each iteration
dStims = zeros(degree + 1, distortIterations);
dStims(:, 1) = seeds(:, 1);     % initialize from provided seed

% Creating storage for all the performance metrics
allPerfs = zeros(distortIterations, 1);     % primary performance metric
allRewards = zeros(distortIterations, 1);   % reward indicator returned by spatialSim
allL2ns = zeros(distortIterations, 1);      % L^2 norms
allSuccess = zeros(distortIterations, 2);   % success flag for both populations

% Evaluate the initial seed
[allPerfs(1), allRewards(1), allL2ns(1), allSuccess(1, :)] = spatialSim(...
    dStims(:, 1), target, stimLength, resolution, totalLength);

%% Iterative distortion loop
for counter = 1:distortIterations - 1
    fprintf('distorting %d\n', counter);
    [dStims(:, counter + 1), allPerfs(counter + 1), allRewards(counter + 1), ...
        allL2ns(counter + 1), allSuccess(counter + 1, :)] = ...
        distorting(dStims(:, counter), stimLength, resolution, totalLength, ...
        popSize, allPerfs(counter), allRewards(counter), ...
        allL2ns(counter), allSuccess(counter, :), target, degree);

    fprintf('performance: %f\n', allPerfs(counter + 1));
end

%% Save results
save(['DistortedData' int2str(jobID) '.mat']);

end

%% jitter - create a randomized perturbation of a polynomial stimulus
function stimFinal = jitter(stim, stimLength, totalLength, real_locs, imag_locs, resolution, target)
% jitter    Return a perturbed polynomial (as coefficient vector) that
% keeps simular L^2 energy but moves the real derivative roots slightly and
% keeps complex roots unchanged.
%
% Inputs:
%   stim        polynomial coefficients of the parent stimulus (highest-first)
%   stimLength  stimulus duration
%   totalLength unused in this function but kept for signature compatibility
%   real_locs   real roots of the derivative of the parent polynomial
%   imag_locs   complex roots of the derivative of the parent polynomial
%   resolution  time resolution (used only for numeric integration)
%   target      desired target population (used to accept/reduce amplitude)
%
% Output:
%   stimFinal   new polynomial coefficient vector (scaled)

% Compute intervals between real derivative roots and jitter their lengths
intervals = [real_locs(1); diff(real_locs); 1];         % include end interval to stim end
intScaling = 1 + 0.25 * randn(length(intervals), 1);    % Gaussian jitter
nIntervals = intScaling .* intervals;       % Renormalize so total interval sum is unchanged
nIntervals = nIntervals * sum(intervals) / sum(nIntervals);
newLocs = [0; cumsum(nIntervals)];          % new knot locations
newLocs(1,:) = [];                          % remove initial zero
newLocs(size(newLocs,1),:) = [];            % remove last cumulative (equal end)

% Reconstruct derivative roots: new real roots plus unchanged complex roots
new_r = [newLocs; imag_locs];

% Form polynomial from derivative roots, then integrate to get new stimulus
% polynomial
new_der = poly(new_r);          % derivative polynomial coefficients
new_p = polyint(new_der);       % integrate derivative to obtain new polynomial

% Shift the polynomial so its integral over [0, stimLength] is 0
% by computing mean over interval and subtract
c = diff(polyval(polyint(new_p),[0 stimLength]))/stimLength;
new_p(size(new_p, 2)) = new_p(size(new_p, 2)) - c;  % Adjust constant term to enforce zero-mean integral

% Match L^2 energy (approx integral of squared stimulus) to parent stimulus
L_2_old = trapz(0:0.01:stimLength, polyval(stim, 0:0.01:stimLength).^2);
L_2_new = trapz(0:0.01:stimLength, polyval(new_p, 0:0.01:stimLength).^2);
alpha = sqrt(L_2_old/L_2_new);
new_p_temp = alpha * new_p;     % scale to match energy

% Evaluate candidate via sptaialSim and enforce strict selective reward:
% If spatialSim reports a selective success, ensure we do not exceed that
[~, reward, ~, success] = spatialSim(new_p_temp, target, ...
    stimLength, resolution, totalLength);
if ((target == 1 && success(1) == 1 && success(2) == 0) || ...
        (target == 2 && success(1) == 0 && success(2) == 1))
    reward = 1;
end

% If the stimulus selectively activates the target neuron, we titrate the
% amplitude down 
if (reward == 1)
    weight = 1;
    while (reward == 1)
        weight = weight - 0.01;
        new_p_temp = weight * alpha * new_p;
        
%         hold on; 
%         plot(polyval(new_p_temp, linspace(0, stimLength, stimLength / resolution + 1)), 'r');
%         hold off;

        [~, reward, ~, success] = spatialSim(new_p_temp, target, ...
            stimLength, resolution, totalLength);
        [weight, success]
    end
    weight = weight + 0.01;
    new_p_temp = weight * alpha * new_p;
end

stimFinal = new_p_temp;
end

function [bestStim, bestPerf, bestReward, bestL2ns, bestSuccess] = distorting( ...
    bestStim, sLength, res, tLength, popSize, bestPerf, bestReward, ...
    bestL2ns, bestSuccess, target, degree)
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
        imag_locs, res, target)';

    [popPerf(population), popReward(population), popL2ns(population), ...
        popSuccess(population, :)] = spatialSim(allStims(:, population), ...
        target, sLength, res, tLength);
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