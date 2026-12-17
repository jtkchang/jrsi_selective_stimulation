zt = linspace(0, 500, 5001);
freqs = linspace(0, 100, 5001);
z = sin((zt / 1000) .* (2 * pi * freqs));

% Calculate the resulting electric field at each of the other locations
options = odeset('RelTol', 1e-2, 'AbsTol', 1e-10, 'MaxStep', 1e-2);

[Tx1, X1] = ode45(@(t, y) hh1(t, y, zt, z, 500), [0 500], ...
    [0.0026, 0.0529, 0.3177, 0.596], options);
[Tx2, X2] = ode45(@(t, y) hh2(t, y, zt, z, 500), [0 500], ...
    [0.0026, 0.0529, 0.3177, 0.596], options);

X1i = interp1(Tx1, X1(:, 1), zt);
X2i = interp1(Tx2, X2(:, 1), zt);

[X1_upper, X1_lower] = envelope(X1i, 100, 'peak');
[X2_upper, X2_lower] = envelope(X2i, 100, 'peak');

% figure(5); 
% subplot(5, 1, 1); plot(zt / 5, X1i); hold on; plot(zt / 5, X1_upper);
% subplot(5, 1, 2); plot(zt / 5, X2i); hold on; plot(zt / 5, X2_upper);
% subplot(5, 1, 3); plot(zt / 5, abs(X2_upper - X1_upper));

figure(1); 
subplot(3, 1, 1); plot(zt, z);
subplot(3, 1, 2); plot(Tx1, X1(:, 1));
subplot(3, 1, 3); plot(Tx2, X2(:, 1));

load('DistortedData11_2.mat');
ztAll = 0:0.1:50;
stimIndex = 299;
zt1 = 0:resolution:stimIndex * resolution;
finalStim1 = zeros(size(ztAll));
finalStim1(1:stimIndex + 1) = polyval(dStims(:, end), zt1);

load('DistortedData14_3.mat');
stimIndex = 300;
zt2 = 0:resolution:stimIndex * resolution;
finalStim2 = zeros(size(ztAll));
finalStim2(1:stimIndex + 1) = polyval(dStims(:, end), zt2);

% differences2 = zeros(4500, 1);
% differences3 = zeros(4500, 1);

% for counter = 1:4500
%     figure(2); 
%     subplot(3, 1, 1); plot(zt, z); 
%     hold on; plot(ztAll + counter * 0.1, finalStim1); 
%     plot(ztAll + counter * 0.1, finalStim2);
%     hold off;
%     corrFreqs = z(counter:counter + 500);
%     differences2(counter) = sum((finalStim1(134:287) - corrFreqs(134:287)) .^ 2);
%     differences3(counter) = sum((finalStim2(175:295) - corrFreqs(175:295)) .^ 2);
%     subplot(3, 1, 3);
%     plot(differences2); hold on; 
%     plot(differences3); hold off;
%     drawnow;
% end

differences2 = conv(finalStim1(134:287)/max(abs(finalStim1(134:287))), z);
differences3 = conv(finalStim2(175:295)/max(abs(finalStim2(175:295))), z);

[diff2_upper, diff2_lower] = envelope(differences2, 100, 'peak');
[diff3_upper, diff3_lower] = envelope(differences3, 100, 'peak');

% figure(5); 
% subplot(5, 1, 4); plot((0.1:0.1:450) / 5, diff2_upper);
% subplot(5, 1, 5); plot((0.1:0.1:450) / 5, diff3_upper);

% figure(3);
% subplot(5, 1, 1); plot(zt, z);
% subplot(5, 1, 2); plot(Tx1, X1(:, 1)); 
% subplot(5, 1, 3); plot(0.1:0.1:450, differences2);
% subplot(5, 1, 4); plot(Tx2, X2(:, 1)); 
% subplot(5, 1, 5); plot(0.1:0.1:450, differences3);

figure(2);
subplot(3, 1, 1); plot(zt, z);
subplot(3, 1, 2); plot(zt, X1_upper);
subplot(3, 1, 3); plot(zt, diff2_upper(77:end-77));
% subplot(3, 1, 3); plot(zt(1:4500), diff2_upper);

figure(2);
subplot(3, 1, 1); plot(zt, z);
subplot(3, 1, 2); hold on; plot(zt, X2_upper);
subplot(3, 1, 3); hold on; plot(zt, diff3_upper(61:end-60));
% subplot(3, 1, 3); hold on; plot(zt(1:4500), diff3_upper);