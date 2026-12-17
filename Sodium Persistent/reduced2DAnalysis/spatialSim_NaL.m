function [performance, reward, l2n, success] = spatialSim_NaL(input1, target, ...
    stimLength, resolution, totalLength, g_NaL)

inputStim = zeros(totalLength / resolution + 1, 1);
inputStim(1:int16(stimLength / resolution + 1), 1) = polyval(input1, linspace(0, stimLength, int16(stimLength / resolution + 1)));

% Calculating l2-norm
zt = linspace(0, totalLength, totalLength / resolution + 1);
l2n = trapz(zt, inputStim .^ 2);

% Storage for all the resulting electric fields
% allResponses = zeros(501, 2);
success = zeros(1, 2);

% Calculate the resulting electric field at each of the other locations
options = odeset('RelTol', 1e-2, 'AbsTol', 1e-10, 'MaxStep', 1e-2);

% init_no_nal = [0 0 0 0];
% init_nal = [0 0 0 0];

init_no_nal = [0.0036    0.3177    ];
switch g_NaL
    case 0.05
        init_nal    = [3.7588    0.3765    ];
    case 0.04
        init_nal    = [2.9973    0.3645    ];
    case 0.03
        init_nal    = [2.3838    0.3547    ];
    case 0.02
        init_nal    = [1.6942    0.3439    ];
    case 0.01
        init_nal    = [0.9116    0.3317    ];
        % init_nal  = [0.9434    0.3322];
end

[Tx1, X1] = ode45(@(t, y) hh_NaL_2d(t, y, input1, stimLength, 0), [0 totalLength], init_no_nal, options); 
[Tx2, X2] = ode45(@(t, y) hh_NaL_2d(t, y, input1, stimLength, g_NaL), [0 totalLength], init_nal, options); 

% allResponses(:, 1) = interp1(Tx1, X1(:, 1), zt);
if (max(X1(:, 1)) > 20)
    success(1) = 1;
end

% allResponses(:, 2) = interp1(Tx2, X2(:, 1), zt);
if (max(X2(:, 1)) > 20)
    success(2) = 1;
end

% figure(1);
% subplot(2, 1, 1); plot(zt, -inputStim);
% subplot(2, 1, 2); plot(Tx1, X1(:, 1)); 
% hold on; plot(Tx2, X2(:, 1), 'r'); hold off;
% drawnow;

reward = 0;
if ((target == 1 && success(1) == 1 && success(2) == 0) || ...
        (target == 2 && success(1) == 0 && success(2) == 1))
    reward = 1;

%     [~, loc] = findpeaks(X1(:, 1), 'minpeakheight', 50);

%     if (~isnan(loc))
%         figure(2);
%         subplot(3, 1, 1); hold on; plot(zt - Tx1(loc(1)), -inputStim);
%         subplot(3, 1, 2); hold on; plot(Tx1 - Tx1(loc(1)), X1(:, 1));
%         subplot(3, 1, 3); hold on; plot(Tx2 - Tx1(loc(1)), X2(:, 1));
%         drawnow
% 
%         figure(3); 
%         subplot(3, 2, 1); hold on; plot(zt - Tx1(loc(1)), -inputStim);
%         subplot(3, 2, 3); hold on; plot(Tx1 - Tx1(loc(1)), X1(:, 1));
%         subplot(3, 2, 5); hold on; plot(Tx1 - Tx1(loc(1)), X1(:, 2));
% %         subplot(5, 2, 7); hold on; plot(Tx1 - Tx1(loc(1)), X1(:, 3));
% %         subplot(5, 2, 9); hold on; plot(Tx1 - Tx1(loc(1)), X1(:, 4));
%         
%         subplot(3, 2, 2); hold on; plot(zt - Tx1(loc(1)), -inputStim);
%         subplot(3, 2, 4); hold on; plot(Tx2 - Tx1(loc(1)), X2(:, 1));
%         subplot(3, 2, 6); hold on; plot(Tx2 - Tx1(loc(1)), X2(:, 2));
% %         subplot(5, 2, 8); hold on; plot(Tx2 - Tx1(loc(1)), X2(:, 3));
% %         subplot(5, 2, 10); hold on; plot(Tx2 - Tx1(loc(1)), X2(:, 4));
%     end
end

% include a penalty if nothing is firing
performance = reward * 1000 - l2n;
% fprintf('finalL2n: %f, finalReward: %f, performance: %f\n', l2n, reward, performance);