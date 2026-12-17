totalLength = 50;
resolution = 0.1;
stimLength = 30;

options = odeset('RelTol', 1e-2, 'AbsTol', 1e-4, 'MaxStep', 1e-2);

strDurCurve = zeros(300, 5);

for gNaP_counter = 1:6
    % for dur = 0.1:0.1:30
    for durCounter = 1:300
        dur = durCounter / 10;
        str = 0;

        while str <= 100
            switch gNaP_counter
                case 1
                    [Tx1, X1] = ode45(@(t, y) norm_hh_NaL_4d(t, y, -str, dur, 0),    [0 totalLength], [0.0026    0.0529    0.3177    0.5960], options);
                case 2
                    [Tx1, X1] = ode45(@(t, y) norm_hh_NaL_4d(t, y, -str, dur, 0.01), [0 totalLength], [0.9116    0.0589    0.3317    0.5638], options);
                case 3
                    [Tx1, X1] = ode45(@(t, y) norm_hh_NaL_4d(t, y, -str, dur, 0.02), [0 totalLength], [1.6942    0.0645    0.3439    0.5359], options);
                case 4
                    [Tx1, X1] = ode45(@(t, y) norm_hh_NaL_4d(t, y, -str, dur, 0.03), [0 totalLength], [2.3838    0.0698    0.3547    0.5111], options);
                case 5
                    [Tx1, X1] = ode45(@(t, y) norm_hh_NaL_4d(t, y, -str, dur, 0.04), [0 totalLength], [2.9973    0.0749    0.3645    0.4890], options);
                case 6
                    [Tx1, X1] = ode45(@(t, y) norm_hh_NaL_4d(t, y, -str, dur, 0.05), [0 totalLength], [3.5571    0.0797    0.3730    0.4690], options);
            end

            figure(1); plot(Tx1, X1(:, 1));
            drawnow; 

            fprintf("NaL: %d\tDuration: %f\tStrength: %f\n", (gNaP_counter - 1) / 100, dur, str);
            if (max(X1(:, 1)) >= 30)
                strDurCurve(durCounter, gNaP_counter) = str;
                break;
            end
            str = str + 0.1;
        end
    end
end

figure; plot(strDurCurve);