totalLength = 30;
resolution = 0.1;
stimLength = 30;

options = odeset('RelTol', 1e-2, 'AbsTol', 1e-4, 'MaxStep', 1e-2);

strDurCurve = zeros(300, 3);

for type = 2:3
    for cycleLength_counter = 1:300
        cycleLength = cycleLength_counter / 10;
        str = 0;

        while str <= 100
            switch type
                case 2
                    [Tx1, X1] = ode45(@(t, y) hh1(t, y, -str, cycleLength), [0 totalLength], [0.0026, 0.0529, 0.3177, 0.596], options);
                case 3
                    [Tx1, X1] = ode45(@(t, y) hh2(t, y, -str, cycleLength), [0 totalLength], [0.0026, 0.0529, 0.3177, 0.596], options);
            end

            figure(1); plot(Tx1, X1(:, 1));
            fprintf("Type: %d\tCycleLength: %f\tStrength: %f\n", type, cycleLength, str);

            if max(X1(:,1)) >= 30
                strDurCurve(cycleLength_counter, type) = str;
                break;
            end
            str = str + 0.1;
        end
    end
end

figure; plot(strDurCurve);