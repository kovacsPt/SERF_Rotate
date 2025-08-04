% Fájl elérési útja
filename = 'D:\Munkak\ZBL\Measurements\Wigner_ZBLLabor\Forgatas\SERF_rotate_v2.txt';

% Adatok beolvasása
opts = detectImportOptions(filename, 'Delimiter', '\t');
opts = setvartype(opts, 1, 'string'); % Első oszlop (irány) legyen string
data = readtable(filename, opts);

% Tartalom megjelenítése
disp(data)

angles = [0, 45, 90, 135, 180, 225, 270, 315, 360];

sinmodel = @(b, angles) b(1)*sind(angles + b(2)) + b(3); % b = [A, w, phi, C]
func_Rx = @(alpha, beta) ([cosd(alpha)*sind(beta); sind(alpha); cosd(alpha)*cosd(beta)]);  
func_Ry = @(gamma, delta) ([cosd(gamma)*sind(delta); sind(gamma); cosd(gamma)*cosd(delta)]);
func_rotMtx_Z = @(theta, phi) ([cosd(theta+phi), -sind(theta+phi), 0; sind(theta+phi), cosd(theta+phi), 0; 0, 0, 1]); %%% Rotation is positive CCW

model1 = @(x, rotangle) ((dot([x(1), x(2), x(3)], func_rotMtx_Z(rotangle, x(12))*func_Rx(x(4), x(5))))*x(8)+x(10));
model2 = @(x, rotangle) ((dot([x(1); x(2); x(3)], func_rotMtx_Z(rotangle, x(12))*func_Ry(x(6), x(7))))*x(9)+x(11));

serf = {'SERF - No11', 'SERF - No12', 'SERF - No13', 'SERF - No14', 'SERF - No15', 'SERF - No17', 'SERF - No17b'};

fields = fieldnames(data);
for i=2:4:26 % 18
    
    SERFx = data.(fields{i}).*data.(fields{i+1});
    SERFy = data.(fields{i+2}).*data.(fields{i+3});
    SERFx = SERFx(:);
    SERFy = SERFy(:);    
    residual1 = @(b) sum((arrayfun(@(t) model1(b, t), angles(:)) - SERFx(:)).^2);
    residual2 = @(b) sum((arrayfun(@(t) model2(b, t), angles(:)) - SERFy(:)).^2);
    residual = @(b) sum((arrayfun(@(t) model1(b, t), angles(:)) - SERFx(:)).^2) + sum((arrayfun(@(t) model2(b, t), angles(:)) - SERFy(:)).^2);

    maxB = vecnorm([max(SERFx)-mean(SERFx), max(SERFy)-mean(SERFy)]);
    b0 = [0, 0, 0, 0, 0, 90, 0, 1, 1, mean(SERFx), mean(SERFy), 0];
    lb = [-maxB, -maxB, -maxB, -20, 0, -90, 0, 1, 1, mean(SERFx)-maxB/10, mean(SERFy)-maxB/10, 0];
    ub = [maxB, maxB, maxB, 20, 360, 90, 360, 1, 1, mean(SERFx)+maxB/10, mean(SERFy)+maxB/10, 360];
    opts = optimoptions(@fmincon, 'MaxFunEvals', 1000, 'MaxIter', 2000, 'Algorithm', 'sqp'); % , 'Display', 'iter');
    [b_result1, fval] = fmincon(residual, b0, [], [], [], [], lb, ub, [], opts);
    [b_result2, fval] = fmincon(residual, b0, [], [], [], [], lb, ub, [], opts);
    [b_result, fval] = fmincon(residual, b0, [], [], [], [], lb, ub, [], opts);

    angle_Comp1Comp2 = acosd(dot(func_Rx(b_result(4), b_result(5)), func_Ry(b_result(6), b_result(7)))); 
    res = residual(b_result)/(vecnorm(b_result(1:3))^2);

    figure, subplot(2, 1, 1);
    plot(angles, SERFx, 'o')
    hold on
    plot(1:360, arrayfun(@(t) model1(b_result, t), 1:360), 'r-');
    title([serf{(i-2)/4+1}, ' X']);
    xlabel('Angle [deg]');
    ylabel('X [pT]');
    grid on;
    txt1 = sprintf('\\alpha = %.2f\n\\beta = %.2f\nScale = %.2f\nOffset = %.2f', [b_result(4), b_result(5), b_result(8), b_result(10)]);
    text(180, mean(SERFx), txt1, 'VerticalAlignment', 'top', 'FontSize', 10, 'BackgroundColor', 'w');
    txt2 = sprintf('X = %.1f\nY = %.1f\nZ = %.1f\nRes = %.3f\n\\Phi = %.1f\n\\Lambda = %.1f', [b_result(1), b_result(2), b_result(3), res, b_result(12), angle_Comp1Comp2]);
    text(90, max(SERFx), txt2, 'VerticalAlignment', 'top', 'FontSize', 10, 'BackgroundColor', 'w');

    subplot(2, 1, 2);
    plot(angles, SERFy, 'o')
    hold on
    plot(1:360, arrayfun(@(t) model2(b_result, t), 1:360), 'r-');
    title([serf{(i-2)/4+1}, ' Y']);
    xlabel('Angle [deg]');
    ylabel('Y [pT]');
    grid on;
    txt = sprintf('\\gamma = %.2f\n\\delta = %.2f\nScale = %.2f\nOffset = %.2f', [b_result(6), b_result(7), b_result(9), b_result(11)]);
    text(180, mean(SERFy), txt, 'VerticalAlignment', 'top', 'FontSize', 10, 'BackgroundColor', 'w');
end

