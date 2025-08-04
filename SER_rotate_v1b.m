clearvars
% Fájl elérési útja
filename = 'D:\Munkak\ZBL\Measurements\Wigner_ZBLLabor\Forgatas\SERF_rotate_v2.txt';

% Adatok beolvasása
opts = detectImportOptions(filename, 'Delimiter', '\t');
opts = setvartype(opts, 1, 'string'); % Első oszlop (irány) legyen string
data = readtable(filename, opts);

Theta = [0, 45, 90, 135, 180, 225, 270, 315, 360];

b0 = [7*1000,-2.3*1000, -7.1*1000, 0, 0, 0, 1, 0, 90, 0, 1, 0];   %%% [1:B(x), 2:B(y), 3:B(z), 4:phase, 5:alpha, 6:beta, 7:sc(comp1), 8:offs(comp1), 9:gamma, 10:delta, 11:sc(comp2), 12:offs(comp2)]
lim = [-20000, 20000; -20000, 20000; -20000, 20000; -180 180; -10, 10; -180, 180; 0, 100; -500, 500; -10, 10; -180, 180; 0, 100; -500, 500];

func_rotMtx_X = @(theta, phase) ([1, 0, 0; 0,cosd(theta+phase), -sind(theta+phase); 0, sind(theta+phase), cosd(theta+phase)]); %%% Rotation is positive CCW
func_rotMtx_Y = @(theta, phase) ([cosd(theta+phase), 0, sind(theta+phase); 0, 1, 0; -sind(theta+phase), 0, cosd(theta+phase)]);
func_rotMtx_Z = @(theta, phase) ([cosd(theta+phase), -sind(theta+phase), 0; sind(theta+phase), cosd(theta+phase), 0; 0, 0, 1]);
func_C1 = @(alpha, beta) func_rotMtx_Z(beta,0)*(func_rotMtx_X(alpha, 0)*[0;0;1]);
func_C2 = @(gamma, delta) func_rotMtx_Z(delta,0)*(func_rotMtx_X(gamma, 0)*[0;0;1]);
model1 = @(x, rotangle) ((dot([x(1), x(2), x(3)], func_rotMtx_Z(rotangle, x(4))*func_C1(x(5), x(6)))+x(8))*x(7));
model2 = @(x, rotangle) ((dot([x(1); x(2); x(3)], func_rotMtx_Z(rotangle, x(4))*func_C2(x(9), x(10)))+x(12))*x(11));

serf = {'SERF - No11', 'SERF - No12', 'SERF - No13', 'SERF - No14', 'SERF - No15', 'SERF - No17', 'SERF - No17b'};

fields = fieldnames(data);
for i=18:4:19 % 18
    
    SERFx = data.(fields{i}).*data.(fields{i+1});
    SERFy = data.(fields{i+2}).*data.(fields{i+3});
    % SERFx = SERFx(:);
    % SERFy = SERFy(:);    

    residual = @(b) sum((arrayfun(@(t) model1(b, t), Theta(:)) - SERFx(:)).^2) + sum((arrayfun(@(t) model2(b, t), Theta(:)) - SERFy(:)).^2);

    b0(8) = mean(SERFx); b0(12) = mean(SERFy); % b0(3) = max(SERFx)-mean(SERFx); b0(2) = max(SERFy)-mean(SERFy); b0(1) = 0; % max(SERFy)-mean(SERFy);
    lb = b0+lim(:,1)';
    ub = b0+lim(:,2)';

    opts = optimoptions(@fmincon, 'MaxFunEvals', 1000, 'MaxIter', 2000, 'Algorithm', 'sqp'); % , 'Display', 'iter');
    [b_result, fval] = fmincon(residual, b0, [], [], [], [], lb, ub, [], opts);

    angle_Comp1Comp2 = acosd(dot(func_C1(b_result(5), b_result(6)), func_C2(b_result(9), b_result(10)))); 
    res = residual(b_result)/(vecnorm(b_result(1:3))^2);

    figure, subplot(2, 1, 1);
    h1 = plot(Theta, SERFx, 'o');
    hold on
    plot(1:360, arrayfun(@(t) model1(b_result, t), 1:360), 'r-');
    title([serf{(i-2)/4+1}, ' X']);
    xlabel('Angle [deg]');
    ylabel('X [pT]');
    xlim([0, 360])
    grid on;
    ax1 = gca;
    ax1.Position(3) = 0.6; % Width
    txt1 = sprintf('\\alpha = %.2f\n\\beta = %.2f\nScale = %.2f\nOffset = %.2f\n', [b_result(5), b_result(6), b_result(7), b_result(8)]);
    txt2 = sprintf('X = %.1f\nY = %.1f\nZ = %.1f\nRes = %.3f\n\\Lambda = %.1f', [b_result(1), b_result(2), b_result(3), res, angle_Comp1Comp2]);
    text(400, mean(SERFx), [txt1,txt2], 'VerticalAlignment', 'top', 'FontSize', 10, 'BackgroundColor', 'w');
    % text(400, max(SERFx), txt2, 'VerticalAlignment', 'top', 'FontSize', 10, 'BackgroundColor', 'w');

    subplot(2, 1, 2);
    plot(Theta, SERFy, 'o')
    hold on
    plot(1:360, arrayfun(@(t) model2(b_result, t), 1:360), 'r-');
    title([serf{(i-2)/4+1}, ' Y']);
    xlabel('Angle [deg]');
    ylabel('Y [pT]');
    xlim([0, 360])
    grid on;
    ax2 = gca;
    ax2.Position(3) = 0.6; % Width
    txt = sprintf('\\gamma = %.2f\n\\delta = %.2f\nScale = %.2f\nOffset = %.2f', [b_result(9), b_result(10), b_result(11), b_result(12)]);
    text(400, mean(SERFy), txt, 'VerticalAlignment', 'top', 'FontSize', 10, 'BackgroundColor', 'w');
end

