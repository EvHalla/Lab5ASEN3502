clc; clear; close all;

task2_2;

%a
win = nist_vtec.t_hr >= 14 & nist_vtec.t_hr <= 18;
[coef, r2] = linreg(nist_vtec.t_hr(win), nist_vtec.vtec(win));

tec = coef(1) + coef(2)*t;

fprintf('\na0 = %.4f TECU, a1 = %.4f TECU/hr, r2 = %.4f\n',coef(1), coef(2), r2);
fprintf('TEC at %.2f hr = %.3f TECU\n', t, tec);

%b
tec_iono = @(sats,p) iono_delay(elevation_deg(sats,p), tec);

tic;
[theta_tec, J_tec, ~, output_tec] = fminsearch(@(th) gps_cost(th, sats, P, tec_iono), theta0, opts);
elapsed_tec = toc;

err_tec = E * (theta_tec(1:3) - p_true);

fprintf('%d iterations, %d function evals, %.3f s\n', output_tec.iterations, output_tec.funcCount, elapsed_tec);

%c
fprintf('\n%-15s %9s %9s %9s %9s\n', '', 'East', 'North', 'Up', '3D');
fprintf('%-15s %9.3f %9.3f %9.3f %9.3f\n','No correction', err, norm(err));
fprintf('%-15s %9.3f %9.3f %9.3f %9.3f\n','TEC corrected', err_tec, norm(err_tec));

%d
delay = tec_iono(sats, theta_tec(1:3));

fprintf('\nb (no correction) = %.3f m\n', theta(4));
fprintf('b (TEC corrected) = %.3f m\n', theta_tec(4));
fprintf('mean iono delay = %.3f m\n', mean(delay));

%e
[lat, lon, h] = ecef2lla_simple(theta_tec(1:3));

fprintf('\nlat = %.6f, lon = %.6f, h = %.2f m\n', lat, lon, h);
