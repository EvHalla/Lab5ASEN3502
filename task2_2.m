clc; clear; close all;

load('lab5_gnss.mat');
load('lab5_nist_vtec.mat');

p_true = NIST.p_true(:);
E = enu_matrix(NIST.lat, NIST.lon);

opts = optimset('TolX', 1e-3, 'TolFun', 1e-8, 'MaxFunEvals', 5000, 'MaxIter', 2000);

%find epoch
times = unique(obs.t_hr);
[~, i] = min(abs(times - 16));
t = times(i);
idx = obs.t_hr == t;

sats = [obs.SatX(idx), obs.SatY(idx), obs.SatZ(idx)];
P = obs.C1C_corr(idx);

p0 = lla2ecef_simple(40, -105, 0);
theta0 = [p0; 30];

start_err = E * (p0 - p_true);

no_iono = @(sats,p) zeros(size(sats,1),1);

tic;
[theta, J, exitflag, output] = fminsearch(@(th) gps_cost(th, sats, P, no_iono), theta0, opts);
elapsed = toc;

err = E * (theta(1:3) - p_true);

fprintf('Epoch %.2f hr, %d sats\n', t, length(P));
fprintf('Start guess error (ENU): %.1f %.1f %.1f m, 3D = %.1f m\n', start_err, norm(start_err));
fprintf('ENU error: %.3f %.3f %.3f m, 3D = %.3f m\n', err, norm(err));
fprintf('b = %.3f m\n', theta(4));
fprintf('%d iterations, %d function evals, %.3f s\n', output.iterations, output.funcCount, elapsed);

