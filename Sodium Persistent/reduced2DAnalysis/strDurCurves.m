totalLength = 50;
resolution = 0.1;
stimLength = 30;

options = odeset('RelTol', 1e-2, 'AbsTol', 1e-4, 'MaxStep', 1e-2);

strDurCurve = zeros(300, 5);

for gNaP_counter = 1:5
    maxStr = 50;
    % for dur = 0.1:0.1:30
    for durCounter = 1:300
        dur = durCounter / 10;

        for str = maxStr:-0.1:0
            zt = 0:0.1:30;0
            input1 = zeros(301, 1);
            input1(1:durCounter + 1) = -str;

            switch gNaP_counter
                case 1
                    [Tx1, X1] = ode45(@(t, y) norm_hh_NaL_2d(t, y, zt, input1, stimLength, 0), [0 totalLength], [0.0036    0.3177    ], options);
                case 2
                    [Tx1, X1] = ode45(@(t, y) norm_hh_NaL_2d(t, y, zt, input1, stimLength, 0.01), [0 totalLength], [0.9116    0.3317    ], options);
                case 3
                    [Tx1, X1] = ode45(@(t, y) norm_hh_NaL_2d(t, y, zt, input1, stimLength, 0.02), [0 totalLength], [1.6942    0.3439    ], options);
                case 4
                    [Tx1, X1] = ode45(@(t, y) norm_hh_NaL_2d(t, y, zt, input1, stimLength, 0.03), [0 totalLength], [2.3838    0.3547    ], options);
                case 5
                    [Tx1, X1] = ode45(@(t, y) norm_hh_NaL_2d(t, y, zt, input1, stimLength, 0.04), [0 totalLength], [2.9973    0.3645    ], options);
            end
            subplot(2, 1, 1); plot(0:0.1:30, input1);
            subplot(2, 1, 2); plot(Tx1, X1(:, 1));

            fprintf("NaL: %d\tDuration: %f\tStrength: %f\n", (gNaP_counter - 1) / 100, dur, str);
            if (max(X1(:, 1)) < 20)
                strDurCurve(durCounter, gNaP_counter) = str;
                maxStr = str + 0.1;
                break;
            end
        end
    end
end

figure; plot(strDurCurve);