function selectivePDAAll(jobID, diameter1, diameter2)
distortIterations = 10000;

% Stimulus parameters
degree = 10;

% Target node
node = 21;

% Initializing stimuli
dStims = zeros(degree + 1, distortIterations);
load(['crrssSeeds' int2str(diameter1) '-' int2str(diameter2) '-21a-2.mat'], 'seeds', 'diameter1', 'diameter2');
dStims(:, 1) = seeds(:, jobID);

% Creating storage for all the performance metrics
allSuccess = zeros(distortIterations, 1);
allL2ns    = zeros(distortIterations, 1);

% Run initial test to collect baseline results
[t1, y1, t2, y2, t3, y3, t4, y4, t5, y5, t6, y6] = systemSimAll(dStims(:, 1), diameter1, diameter2);
[allSuccess(1), allL2ns(1)] = responseEvalAll(t1, y1, t2, y2, t3, y3, t4, y4, t5, y5, t6, y6, dStims(:, 1), node);

for counter = 1:distortIterations - 1
    fprintf('distorting %d\t', counter);
    [dStims(:, counter + 1), allSuccess(counter + 1), allL2ns(counter + 1)] = ...
        distorting(dStims(:, counter), allSuccess(counter), ...
        allL2ns(counter), degree, node);

    fprintf('success: %d\tl2ns: %f\n', allSuccess(counter + 1), allL2ns(counter + 1));
end
save(['DistortedData' int2str(diameter1) '-' int2str(diameter2) '-' int2str(node) '-' int2str(jobID) 'a.mat']);

    function [bestStim, bestSuccess, bestL2n] = distorting( ...
            bestStim, bestSuccess, bestL2n, degree, node)
        % Calculating the L2-norm of the starting seed stimulation as a
        % benchmark for the distortions.  Only used when scaling down
        % threshold = trapz(linspace(res, tLength, tLength / res), stim .^ 2)

        popSize = 10;
        popSuccess = zeros(popSize, 1);
        popL2ns = zeros(popSize, 1);
        popPerf = zeros(popSize, 1);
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
            allStims(:, population) = jitter(bestStim, real_locs, imag_locs)';

            % figure(3);
            % t = 0:0.01:1;
            % plot(t, polyval(bestStim, t / 0.01)); hold on;
            % plot(t, polyval(allStims(:, population), t / 0.01)); hold off;

            [t1, y1, t2, y2, t3, y3, t4, y4, t5, y5, t6, y6] = systemSimAll(allStims(:, population), diameter1, diameter2);
            [popSuccess(population), popL2ns(population)] = responseEvalAll(t1, y1, t2, y2, t3, y3, t4, y4, t5, y5, t6, y6, allStims(:, population), node);
            popPerf(population) = 10000 * popSuccess(population) - popL2ns(population);
            % fprintf('\t distortion #%d\tsuccess: %d\tl2n: %f\tperformance: %f\n', ...
            %     population, popSuccess(population), popL2ns(population), popPerf(population));
        end

        bestPerf = 10000 * bestSuccess - bestL2n;

        [x, i] = max(popPerf);
        if (x > bestPerf)
            bestStim = allStims(:, i);
            bestSuccess = popSuccess(i);
            bestL2n = popL2ns(i);
        end
    end

    function stimFinal = jitter(stim1, real_locs1, imag_locs1)
        % Calculate the intervals of real roots
        intervals1 = [real_locs1(1); diff(real_locs1); 1];
        intScaling1 = 1 + 0.01 * randn(length(intervals1), 1);

        nIntervals1 = intScaling1 .* intervals1;
        nIntervals1 = nIntervals1 * sum(intervals1) / sum(nIntervals1);

        newLocs1 = [0; cumsum(nIntervals1)];
        newLocs1(1,:) = [];
        newLocs1(size(newLocs1,1),:) = [];

        % Combine the new real roots with the complex roots
        new_r1 = [newLocs1; imag_locs1];

        % Find the polynomial with the corresponding new roots
        new_der1 = poly(new_r1);

        % Take the integral of the derivative
        new_p1 = polyint(new_der1);

        % shift than scale
        zt = linspace(0, 100, 101);

        new_p_sh1 = new_p1;
        new_p_sh1(end) = new_p1(end) + mean(polyval(stim1, zt) - polyval(new_p1, zt));
        new_p_shsc1 = sqrt(trapz(zt, polyval(stim1, zt) .^ 2) / trapz(zt, polyval(new_p_sh1, zt) .^ 2)) * new_p_sh1;

        orig = polyval(stim1, zt);
        distorted = polyval(new_p_shsc1, zt);

        X = [ones(length(distorted), 1), distorted'];
        y = orig';
        b = X\y;

        new_p_shsc1 = new_p_shsc1 * b(2);
        new_p_shsc1(end) = new_p_shsc1(end) + b(1);

        stimFinal = new_p_shsc1;
    end
end