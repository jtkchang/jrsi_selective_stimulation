function [success, l2n] = responseEvalAll(t1, y1, t2, y2, t3, y3, t4, y4, t5, y5, t6, y6, input_poly, node)
    success1 = 0;
    success2 = 0;

    stimLength = 1;
    stimRes = 0.01;
    
    if (max(y1(:, 21)) > 50)
        success1 = 1;
    end

    if (max(y2(:, 21)) > 50 || max(y3(:, 21)) > 50 || max(y4(:, 21)) > 50 || max(y5(:, 21)) > 50 || max(y6(:, 21)) > 50)
        success2 = 1;
    end

    success = 0;
    if (success1 == 1 && success2 == 0)
        success = 1;
    end

    t = 0:0.1:stimLength;
    stim = polyval(input_poly, t / stimRes);
    l2n = trapz(t, stim .^ 2);
end