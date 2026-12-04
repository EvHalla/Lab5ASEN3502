
clear;
clc;
close all;

%% Load data and initialize

load('lab5_gnss.mat');
load('lab5_nist_vtec.mat');

p_true = NIST.p_true(:);
E = enu_matrix(NIST.lat, NIST.lon);

opts = optimset('TolX', 1e-3, ...
    'TolFun', 1e-8, ...
    'MaxFunEvals', 5000, ...
    'MaxIter', 2000);

% Initial position and clock offset guess
p0 = lla2ecef_simple(40, -105, 0);
theta0 = [p0; 30];

% All available epochs
times = unique(obs.t_hr);

% Fit linear TEC model between 14 and 18 UTC
win = nist_vtec.t_hr >= 14 & nist_vtec.t_hr <= 18;

[coef, r2] = linreg(nist_vtec.t_hr(win), ...
                   nist_vtec.vtec(win));

% Ionosphere model with no correction
no_iono = @(sats,p) zeros(size(sats,1),1);


%% Solve GPS position throughout the window

times_win = times(times >= 14 & times <= 18);
n = length(times_win);

% Preallocate error matrices
err_no = zeros(3,n);
err_tec = zeros(3,n);

% Store optimization convergence flags
flag_no = zeros(1,n);
flag_tec = zeros(1,n);

for k = 1:n

    % Current epoch
    t = times_win(k);
    idx = obs.t_hr == t;

    % Satellite positions and measured pseudoranges
    sats = [obs.SatX(idx), obs.SatY(idx), obs.SatZ(idx)];
    P = obs.C1C_corr(idx);

    % Calculate TEC at current epoch
    tec = coef(1) + coef(2)*t;

    % Ionospheric delay model
    tec_iono = @(sats,p) ...
        iono_delay(elevation_deg(sats,p), tec);

    % Solve without ionospheric correction
    [theta_no, ~, flag_no(k)] = fminsearch( ...
        @(th) gps_cost(th, sats, P, no_iono), ...
        theta0, opts);

    % Solve with ionospheric correction
    [theta_tec, ~, flag_tec(k)] = fminsearch( ...
        @(th) gps_cost(th, sats, P, tec_iono), ...
        theta0, opts);

    % Convert position errors from ECEF to ENU
    err_no(:,k) = E*(theta_no(1:3) - p_true);
    err_tec(:,k) = E*(theta_tec(1:3) - p_true);

end

fprintf('Solved %d epochs.\n', n);
fprintf('Uncorrected solves converged: %d/%d\n', ...
    sum(flag_no == 1), n);
fprintf('Corrected solves converged: %d/%d\n', ...
    sum(flag_tec == 1), n);

if any(flag_no ~= 1) || any(flag_tec ~= 1)
    warning('Some optimizations did not converge.');
end


%% Plot East, North, and Up errors

components = {'East', 'North', 'Up'};

figure('Color','w');

for k = 1:3

    subplot(3,1,k);

    plot(times_win, err_no(k,:), ...
        'b', 'LineWidth', 1.5);
    hold on;

    plot(times_win, err_tec(k,:), ...
        'r', 'LineWidth', 1.5);

    yline(0, 'k--', 'HandleVisibility','off');

    xlabel('Time (UTC hr)');
    ylabel([components{k}, ' error (m)']);
    title([components{k}, ' Position Error']);

    legend('No correction', 'TEC corrected', ...
        'Location','best');

    xlim([14 18]);
    grid on;

end

sgtitle('GPS Position Errors: 14-18 UTC');


%% Calculate RMS errors

% Without correction
rms_h_no = sqrt(mean(err_no(1,:).^2 + err_no(2,:).^2));
rms_v_no = sqrt(mean(err_no(3,:).^2));
rms_3d_no = sqrt(mean(sum(err_no.^2,1)));

% With TEC correction
rms_h_tec = sqrt(mean(err_tec(1,:).^2 + err_tec(2,:).^2));
rms_v_tec = sqrt(mean(err_tec(3,:).^2));
rms_3d_tec = sqrt(mean(sum(err_tec.^2,1)));

% Display RMS error table
Method = {'No correction'; 'TEC corrected'};

Horizontal = [rms_h_no; rms_h_tec];
Vertical = [rms_v_no; rms_v_tec];
Error3D = [rms_3d_no; rms_3d_tec];

RMS_table = table(Method, Horizontal, Vertical, Error3D);

fprintf('\nRMS Position Errors (m):\n');
disp(RMS_table);


%% Test outside the TEC fitting window (03:00 UTC)

% Find epoch closest to 03:00 UTC
[~,i_out] = min(abs(times - 3));
t_out = times(i_out);

idx = obs.t_hr == t_out;

% Extract satellite data
sats_out = [obs.SatX(idx), obs.SatY(idx), obs.SatZ(idx)];
P_out = obs.C1C_corr(idx);

% Extrapolate linear TEC model
tec_out = coef(1) + coef(2)*t_out;

% Find actual TEC for comparison
[~,i_vtec] = min(abs(nist_vtec.t_hr - t_out));
tec_actual = nist_vtec.vtec(i_vtec);

% Construct ionospheric delay model
iono_out = @(sats,p) ...
    iono_delay(elevation_deg(sats,p), tec_out);

% Solve without correction
[theta_no_out, ~, flag_no_out] = fminsearch( ...
    @(th) gps_cost(th, sats_out, P_out, no_iono), ...
    theta0, opts);

% Solve with extrapolated TEC correction
[theta_tec_out, ~, flag_tec_out] = fminsearch( ...
    @(th) gps_cost(th, sats_out, P_out, iono_out), ...
    theta0, opts);

% Calculate ENU errors
err_no_out = E*(theta_no_out(1:3) - p_true);
err_tec_out = E*(theta_tec_out(1:3) - p_true);

% Display TEC comparison
fprintf('\nOutside fitting window:\n');
fprintf('Epoch: %.2f UTC\n', t_out);
fprintf('Predicted TEC: %.3f TECU\n', tec_out);
fprintf('Actual TEC: %.3f TECU\n', tec_actual);

% Display position error comparison
East = [err_no_out(1); err_tec_out(1)];
North = [err_no_out(2); err_tec_out(2)];
Up = [err_no_out(3); err_tec_out(3)];
Error3D = [norm(err_no_out); norm(err_tec_out)];

Outside_table = table(Method, East, North, Up, Error3D);

fprintf('\nPosition Errors at 03:00 UTC (m):\n');
disp(Outside_table);

if flag_no_out ~= 1 || flag_tec_out ~= 1
    warning('An outside-window optimization did not converge.');
end

%% Verify consistency with Sections 2.2 and 2.3

[~, k16] = min(abs(times_win - 16));

fprintf('\nVerification at %.2f UTC:\n', times_win(k16));

fprintf('No correction ENU: %.3f %.3f %.3f m\n', ...
    err_no(:,k16));

fprintf('TEC corrected ENU: %.3f %.3f %.3f m\n', ...
    err_tec(:,k16));

fprintf('No correction 3D: %.3f m\n', ...
    norm(err_no(:,k16)));

fprintf('TEC corrected 3D: %.3f m\n', ...
    norm(err_tec(:,k16)));

%% Identify failed optimizations

disp('Failed uncorrected epochs (UTC):');
disp(times_win(flag_no ~= 1));

disp('Failed corrected epochs (UTC):');
disp(times_win(flag_tec ~= 1));

%% Identify largest position errors

[max_no, k_no] = max(vecnorm(err_no));
[max_tec, k_tec] = max(vecnorm(err_tec));

fprintf('\nLargest uncorrected error: %.3f m at %.3f UTC\n', ...
    max_no, times_win(k_no));

fprintf('Largest corrected error: %.3f m at %.3f UTC\n', ...
    max_tec, times_win(k_tec));