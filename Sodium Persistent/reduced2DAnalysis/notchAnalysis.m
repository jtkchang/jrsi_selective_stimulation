load('separatrix.mat');

ztAll = 0:0.1:50;

% Setting up parameters
init_no_nal  = [0.0036    0.3177    ];
init_nal5    = [3.7588    0.3765    ];
init_nal4    = [2.9973    0.3645    ];
init_nal3    = [2.3838    0.3547    ];
init_nal2    = [1.6942    0.3439    ];
init_nal1    = [0.9116    0.3317    ];

% Calculate the resulting electric field at each of the other locations
options = odeset('RelTol', 1e-2, 'AbsTol', 1e-10, 'MaxStep', 1e-2);

% Analysis of g_NaL = 0.01
load(['DistortedData001-13.mat']);
hpp_end = 68;
dpp_start = 119;
dpp_end = 179;
filename = 'notchAnalysis1_2D.avi';

% % Analysis of g_NaL = 0.02
% load(['DistortedData002-14.mat']);
% hpp_end = 136;
% dpp_start = 189;
% dpp_end = 300;
% filename = 'notchAnalysis2_2D.avi';

% % Analysis of g_NaL = 0.03
% load(['DistortedData003-16.mat']);
% hpp_end = 66;
% dpp_start = 105;
% dpp_end = 300;
% filename = 'notchAnalysis3_2D.avi';

figure(1);
writerObj = VideoWriter(filename);
writerObj.FrameRate = 5;
open(writerObj);

successes = zeros(100, 2);
zt1 = 0:resolution:dpp_end * resolution;

for i = 2:100 % 100
    inputStim = zeros(totalLength / resolution + 1, 1);
    inputStim(1:int16(stimLength / resolution + 1), 1) = polyval(dStims(:, end), linspace(0, stimLength, int16(stimLength / resolution + 1)));

    % Extract the depolarizing pulse
    inputStim_dpp = inputStim(dpp_start:dpp_end);

    % Extract the notch region
    notch = inputStim(hpp_end:dpp_start);

    % Erase everything after hyperpolarizing pulse
    inputStim(hpp_end + 1:end) = 0;

    % Place the depolarizing pulse 'i' spaces after the hpp_end
    inputStim(hpp_end + i + 1:hpp_end + i + 1 + length(inputStim_dpp) - 1) = inputStim_dpp;

    % Interpolate the notch
    inputStim(hpp_end + 1:hpp_end + i) = interp1(linspace(1, i, length(notch)), notch, 1:i);

    [Tx1a, X1a] = ode45(@(t, y) norm_hh_NaL_2d(t, y, ztAll, inputStim, stimLength, 0), ...
        [0 totalLength], init_no_nal, options);
    [Tx1b, X1b] = ode45(@(t, y) norm_hh_NaL_2d(t, y, ztAll, inputStim, stimLength, 0.01), ...
        [0 totalLength], init_nal1, options);

    if (max(X1a(:, 1)) > 20)
        successes(i, 1) = 1;
    end

    if (max(X1b(:, 1)) > 20)
        successes(i, 2) = 1;
    end
    
    %     [~, loc1] = findpeaks(X1a(:, 1), 'minpeakheight', 50);

    X1ai = interp1(Tx1a, X1a, ztAll);
    X1bi = interp1(Tx1b, X1b, ztAll);

    figure(1);
    %     subplot(3, 1, 1); plot(ztAll - Tx1a(loc1(1)), -inputStim);
    %     subplot(3, 1, 2); plot(ztAll - Tx1a(loc1(1)), X1ai(:, 1));
    %     subplot(3, 1, 3); plot(ztAll - Tx1a(loc1(1)), X1bi(:, 1));

    subplot(3, 2, 2); plot(ztAll, -inputStim);
    subplot(3, 2, 4); plot(ztAll, X1ai(:, 1));
    subplot(3, 2, 6); plot(ztAll, X1bi(:, 1));

    %     figure(1);
    subplot(3, 2, [1,3,5]);
    plot(X1ai(:, 1), X1ai(:, 2)); hold on;
    plot(X1bi(:, 1), X1bi(:, 2));
    x = 1:120;
    scaledX = (-40 + x) * 0.1;
    plot(scaledX, separatrix2(:, 1), 'r--');
    plot(scaledX, separatrix2(:, 2), 'g--');
    axis([-15, 15, 0.25, 0.4]);
    hold off;
    title('Traditional Vs. G_NaL = 0.02')
    drawnow;

    gcf = figure(1);
    frame = getframe(gcf);
    writeVideo(writerObj, frame);
end

close(writerObj);