g_NaL = 0.01;

% Calculate the resulting electric field at each of the other locations
options = odeset('RelTol', 1e-2, 'AbsTol', 1e-10, 'MaxStep', 1e-2);

separatrix3 = zeros(120, 100, 5);
separatrix2 = zeros(120, 5);

for gNaP_counter = 1:1
    g_NaP = ( gNaP_counter - 1) * 0.01;

    for initX_counter = 1:120
        initX = (-40 + initX_counter) * 0.1;

        for initY_counter = 1:500
            initY = initY_counter * 0.001 + 0.250;
            fprintf("G_NaP: %f\tInitX: %f\t InitY: %f\n", g_NaP, initX, initY);

            [Tx, X] = ode45(@(t, y) hh_NaL_2d(t, y, 0, 0, g_NaP), [0 50], [initX, initY], options);

            if (max(X(:, 1)) < 20)
                separatrix3(initX_counter, initY_counter, gNaP_counter) = 1;
                separatrix2(initX_counter, gNaP_counter) = initY;
                break;
            end
        end
    end
end

figure; 
plot(separatrix2);