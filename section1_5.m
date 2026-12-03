clc; clear; close all;

S = load('lab5_nist_vtec.mat');

nist_vtec = S.nist_vtec;

t = nist_vtec.t_hr(:);
y = nist_vtec.vtec(:);

win = (t >= 14) & (t <= 18);

[theta, r2_win] = linreg(t(win), y(win));
a_0 = theta(1);                      
a_1 = theta(2);

y_hat = a_0 + a_1*t;

Sr_day = sum((y - y_hat).^2);
St_day = sum((y - mean(y)).^2);

n = length(y);

r2_day = 1 - (Sr_day/St_day);
RMSE_day = sqrt(Sr_day/n);

Sr_win = sum((y(win) - y_hat(win)).^2);
n_win = length(y(win));
RMSE_win = sqrt(Sr_win/n_win);

fprintf('Regression coefficients:\n');
fprintf('a0 = %.4f TECU\n', a_0);
fprintf('a1 = %.4f TECU/hr\n', a_1);

fprintf('\nFitting Window (14-18 UTC):\n');
fprintf('R^2 = %.4f\n', r2_win);
fprintf('RMSE = %.4f TECU\n', RMSE_win);

fprintf('\nFull Day:\n');
fprintf('R^2 = %.4f\n', r2_day);
fprintf('RMSE = %.4f TECU\n', RMSE_day);

plot(t, y, '-k')
hold on

plot(t, y_hat, 'b--', 'LineWidth', 1.5);

x1 = 14; x2 = 18;
yl = ylim;                   % current y-limits
plot([x1 x1], yl, '--r', 'LineWidth', 1.5)
plot([x2 x2], yl, '--r', 'LineWidth', 1.5)

h = patch([x1 x2 x2 x1], [yl(1) yl(1) yl(2) yl(2)], ...
          [1 0.9 0.9], 'EdgeColor', 'none', 'FaceAlpha', 0.3);
uistack(h, 'bottom')        

xlabel('Hours since midnight (UTC)')
ylabel('Vertical TEC (TECU)')

grid on
hold off