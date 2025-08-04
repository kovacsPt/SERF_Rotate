% Filename to be loaded
filename = 'D:\Munkak\ZBL\Measurements\Wigner_ZBLLabor\Forgatas\SERF_rotate_v2.txt';

opts = detectImportOptions(filename, 'Delimiter', '\t');
opts = setvartype(opts, 1, 'string'); % Első oszlop (irány) legyen string
data = readtable(filename, opts);

sinmodel = @(b, angles) b(1)*sind(angles + b(2)) + b(3); % b = [A, w, phi, C]
angles = [0, 45, 90, 135, 180, 225, 270, 315, 360];
serf = {'SERF - No11', 'SERF - No12', 'SERF - No13', 'SERF - No14', 'SERF - No15', 'SERF - No17', 'SERF - No17b'};

fields = fieldnames(data);
for i=2:4:18 % 18
    
    inp = data.(fields{i}).*data.(fields{i+1});
    init = [max(inp-mean(inp)),0,mean(inp)];
    options = optimset('Display','off');
    coeffs = lsqcurvefit(sinmodel, init, angles', inp, [], [], options);

    figure, subplot(2,1,1)
    y_fit = sinmodel(coeffs, 0:1:360);
    plot(angles, inp, 'bo', 'DisplayName', 'Eredeti adatok');
    hold on;
    plot(0:1:360, y_fit, 'g-', 'DisplayName', 'Illesztett szinusz');
    title([serf{(i-2)/4+1}, ' X']);
    legend();
    grid
    txt = sprintf('A = %.2f\n\\phi = %.2f\nC = %.2f', coeffs);
    text(180, mean(inp), txt, 'VerticalAlignment', 'top', 'FontSize', 10, 'BackgroundColor', 'w');

    inp = data.(fields{i+2}).*data.(fields{i+3});
    init = [max(inp-mean(inp)),0,mean(inp)];
    options = optimset('Display','off');
    coeffs = lsqcurvefit(sinmodel, init, angles', inp, [], [], options);

    subplot(2,1,2)
    y_fit = sinmodel(coeffs, 0:1:360);
    plot(angles, inp, 'bo', 'DisplayName', 'Eredeti adatok');
    hold on;
    plot(0:1:360, y_fit, 'g-', 'DisplayName', 'Illesztett szinusz');
    title([serf{(i-2)/4+1}, ' Y']);
    legend();
    grid
    txt = sprintf('A = %.2f\n\\phi = %.2f\nC = %.2f', coeffs);
    text(180, mean(inp), txt, 'VerticalAlignment', 'top', 'FontSize', 10, 'BackgroundColor', 'w');
    
end


