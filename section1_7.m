S = load('lab5_nist_vtec.mat');

nist_vtec = S.nist_vtec;

t = nist_vtec.t_hr(:);
y = nist_vtec.vtec(:);

win = (t >= 14) & (t <= 18);

[theta, r2_win] = linreg(t(win), y(win));
a_0 = theta(1);                      
a_1 = theta(2);                      

fprintf('Fit (14-18 UTC): a0 = %.4f TECU, a1 = %.4f TECU/hr, r^2 = %.4f\n', a_0, a_1, r2_win);

vtec_14 = a_0 + a_1 * 14;
fprintf('Zenith delay at 14:00 UTC: %.3f m\n',  iono_delay(90, vtec_14));
fprintf('10 deg delay at 14:00 UTC: %.3f m\n',  iono_delay(10, vtec_14));

t_eval    = [14 16 18];                   
vtec_eval = a_0 + a_1 * t_eval;              
el        = 10:1:90;                       

figure; hold on; grid on;
for k = 1:numel(t_eval)
    plot(el, iono_delay(el, vtec_eval(k)), 'LineWidth', 1.5, 'DisplayName', sprintf('%02d:00 UTC (VTEC = %.1f TECU)', t_eval(k), vtec_eval(k)));
end
hold off;
xlabel('Elevation angle (deg)');
ylabel('Ionospheric delay (m)');
title('L1 ionospheric delay vs. elevation');
legend('Location', 'northeast');

I10 = iono_delay(10, vtec_eval);           
I90 = iono_delay(90, vtec_eval);          

fprintf('\n  UTC   VTEC(TECU)   I(90 deg)   I(10 deg)   difference   ratio\n');
for k = 1:numel(t_eval)
    fprintf('%5d   %9.2f   %8.2f m   %8.2f m   %8.2f m   %5.2f\n', t_eval(k), vtec_eval(k), I90(k), I10(k), I10(k) - I90(k), I10(k) / I90(k));
end

fprintf('\nChange from 14:00 to 18:00 UTC:\n');
fprintf('  VTEC:%.2f: %.2f TECU (x%.2f)\n', vtec_eval(1), vtec_eval(3), vtec_eval(3) / vtec_eval(1));
fprintf('  Zenith:%.2f: %.2f m (+%.2f m)\n', I90(1), I90(3), I90(3) - I90(1));
fprintf('  10 deg:%.2f: %.2f m (+%.2f m)\n', I10(1), I10(3), I10(3) - I10(1));


