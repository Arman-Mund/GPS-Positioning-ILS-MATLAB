% =========================================================================
%  Performance Analysis of a Positioning Algorithm using Raw GPS Data
%  Reimplementation of: Rakipi et al., BWCCA 2013
%
%  Idea of the paper in simple words:
%  A GPS receiver measures the distance (pseudorange) to satellites.
%  From 4 or more satellites we can find our position (X, Y, Z) and
%  the receiver clock error. The equations are non-linear, so we start
%  with a rough guess and correct it again and again. This method is
%  called Iterative Least Squares (ILS).
%
%  HOW TO RUN:  Just press Run. Everything is in this one file.
%
%  NOTE ON DATA: The paper used a SAT-SURF receiver and its data file
%  is not public. So this code first creates sample GPS measurements
%  around the SAME true position used in the paper (Lingotto Campus,
%  Turin). The positioning algorithm after that is exactly the paper's
%  algorithm. If a real receiver log is available, only the "create
%  sample data" part inside the loop has to be replaced by the log data.
% =========================================================================

clear;
clc;
close all;
rng(1);                      % fixed seed, so results repeat every run

% ------------------------- Settings --------------------------------------
true_lat   = 45.0353;        % true latitude  of receiver (paper, degrees)
true_lon   = 7.6675;         % true longitude of receiver (paper, degrees)
true_h     = 100;            % true height of receiver (metres)

num_epochs = 2122;           % number of measurement times (paper: 2122)
num_iter   = 5;              % ILS iterations per epoch (paper tested 5 and 10)
cn0_limit  = 37;             % satellites below this C/N0 are removed (dB-Hz)
clock_true = 2500;           % true receiver clock error, in metres

% 13 satellites in total, well spread in the sky. They are ordered so
% that even the first 6 alone are nicely spread out.
base_az  = [0 60 120 180 240 300 30 90 150 210 270 330 200]; % azimuth (deg)
base_el  = [30 55  35  65  30  50 80 25  75  45  70  25  80]; % elevation (deg)
base_cn0 = [44 48  42  50  43  47 49 41  46  45  48  42  47]; % C/N0 of each satellite

% The number of visible satellites changes with time, like in the
% paper: minimum 6, mostly 7, maximum 13. One value for each block of
% 200 epochs - the count stays fixed inside a block, then a satellite
% comes into view or goes out of view and the count changes.
% Note the drop from 13 to 6 in the middle: in the paper exactly this
% made GDOP jump up (their example: GDOP 1.58 to 5.22).
sat_pattern = [7 8 7 6 7 9 13 6 7 8 7];

% ------------------ Convert true position to X, Y, Z ---------------------
% GPS works in ECEF coordinates: X, Y, Z from the centre of the Earth.
a = 6378137;                 % earth semi-major axis (WGS-84)
f = 1 / 298.257223563;       % earth flattening (WGS-84)
e2 = f * (2 - f);

lat = true_lat * pi / 180;
lon = true_lon * pi / 180;
N = a / sqrt(1 - e2 * sin(lat)^2);
true_pos = zeros(1, 3);
true_pos(1) = (N + true_h) * cos(lat) * cos(lon);
true_pos(2) = (N + true_h) * cos(lat) * sin(lon);
true_pos(3) = (N * (1 - e2) + true_h) * sin(lat);

% Rotation matrix: converts a local direction (East, North, Up) at the
% receiver into an ECEF direction. Used to place the satellites.
R = [ -sin(lon),  -sin(lat)*cos(lon),  cos(lat)*cos(lon);
       cos(lon),  -sin(lat)*sin(lon),  cos(lat)*sin(lon);
       0,          cos(lat),           sin(lat)        ];

% ------------------ Storage for results ----------------------------------
est_unweighted = zeros(num_epochs, 3);   % position from simple ILS
est_weighted   = zeros(num_epochs, 3);   % position from weighted ILS
error_unweighted = zeros(num_epochs, 1); % error in metres
error_weighted   = zeros(num_epochs, 1); % error in metres
gdop_all  = zeros(num_epochs, 1);
nsat_all  = zeros(num_epochs, 1);
first_epoch_error = zeros(num_iter, 1);  % to show cold-start convergence

% =========================================================================
%  MAIN LOOP: one pass for every epoch (every measurement time)
% =========================================================================
for epoch = 1:num_epochs

    % ---------- Step 1: Create sample satellite data for this epoch -----
    % In the paper this data came from the receiver log (structures
    % SatPos and ObsL1CA). Here we generate the same kind of data.
    % How many satellites are visible in this block of epochs?
    block = ceil(epoch / 200);
    num_sat = sat_pattern(block);
    sat_pos = zeros(num_sat, 3);
    rho_obs = zeros(num_sat, 1);         % observed pseudoranges
    cn0     = zeros(num_sat, 1);         % C/N0 of each satellite

    for i = 1:num_sat
        % Satellite direction as seen from the receiver.
        % It moves a little every epoch, like a real satellite.
        az = (base_az(i) + epoch * 0.005 + (rand - 0.5) * 4) * pi / 180;
        el = (base_el(i) + (rand - 0.5) * 4) * pi / 180;
        enu = [cos(el)*sin(az), cos(el)*cos(az), sin(el)];  % East,North,Up
        direction = R * enu';                              % now in ECEF

        distance = 20200000 + i * 400000;                  % about 20,200 km
        sat_pos(i, :) = true_pos + distance * direction';

        % Pseudorange = true distance + clock error + measurement noise.
        % A satellite with low C/N0 gives a noisier measurement.
        cn0(i) = base_cn0(i) + (rand - 0.5) * 2;
        sigma = 300 / 10^(cn0(i) / 20);                    % noise level (m)
        noise = sigma * randn;
        rho_obs(i) = distance + clock_true + noise;
    end

    % ---------- Step 2: Remove weak satellites (paper's rule) -----------
    keep = cn0 > cn0_limit;
    sat_pos = sat_pos(keep, :);
    rho_obs = rho_obs(keep);
    cn0     = cn0(keep);
    num_sat = size(sat_pos, 1);
    nsat_all(epoch) = num_sat;

    % ---------- Step 3: Run ILS twice - simple, then weighted -----------
    for run = 1:2

        if run == 1
            W = eye(num_sat);            % simple: all satellites equal
        else
            W = diag(cn0);               % weighted: strong satellite = more weight
        end

        % Cold start: first guess is the centre of the Earth (paper).
        % For the next epoch we could reuse the last answer, but starting
        % from zero every time also works and is simpler to explain.
        Lp = [0, 0, 0, 0];               % [X, Y, Z, clock error]

        for iter = 1:num_iter

            % Build the geometry matrix G, one row per satellite.
            G = zeros(num_sat, 4);
            drho = zeros(num_sat, 1);
            for i = 1:num_sat
                vec = sat_pos(i, :) - Lp(1:3);       % receiver -> satellite
                range_hat = norm(vec);               % predicted distance
                unit_vec = -vec / range_hat;         % direction used in G
                G(i, :) = [unit_vec, 1];
                drho(i) = rho_obs(i) - (range_hat + Lp(4));  % observed - predicted
            end

            % Least squares correction:  dx = (G'WG)^-1 * G'W * drho
            % In MATLAB the backslash solves this in one line.
            dx = (G' * W * G) \ (G' * W * drho);

            Lp = Lp + dx';               % update the guess

            if epoch == 1 && run == 1
                first_epoch_error(iter) = norm(Lp(1:3) - true_pos);
            end
        end

        if run == 1
            est_unweighted(epoch, :) = Lp(1:3);
            error_unweighted(epoch) = norm(Lp(1:3) - true_pos);
            gdop_all(epoch) = sqrt(trace(inv(G' * G)));   % geometry quality
        else
            est_weighted(epoch, :) = Lp(1:3);
            error_weighted(epoch) = norm(Lp(1:3) - true_pos);
        end
    end
end

% =========================================================================
%  Convert the final weighted position back to latitude / longitude
% =========================================================================
x = est_weighted(end, 1);
y = est_weighted(end, 2);
z = est_weighted(end, 3);

est_lon = atan2(y, x);
p = sqrt(x^2 + y^2);
est_lat = atan2(z, p * (1 - e2));
for i = 1:10
    N = a / sqrt(1 - e2 * sin(est_lat)^2);
    est_h = p / cos(est_lat) - N;
    est_lat = atan2(z, p * (1 - e2 * N / (N + est_h)));
end
est_lat = est_lat * 180 / pi;
est_lon = est_lon * 180 / pi;

% =========================================================================
%  Print the results (compare with the paper)
% =========================================================================
fprintf('\n================ RESULTS ================\n');
fprintf('True position      : Lat %.4f , Lon %.4f\n', true_lat, true_lon);
fprintf('Estimated position : Lat %.4f , Lon %.4f , Height %.2f m\n', ...
        est_lat, est_lon, est_h);
fprintf('Mean error (simple ILS)   : %.2f m\n', mean(error_unweighted));
fprintf('Mean error (weighted ILS) : %.2f m\n', mean(error_weighted));
fprintf('Mean GDOP                 : %.2f\n', mean(gdop_all));
fprintf('Satellites per epoch      : %d to %d\n', min(nsat_all), max(nsat_all));
fprintf('Error of epoch 1 after each iteration (cold start):\n');
disp(first_epoch_error');
fprintf('==========================================\n');

% =========================================================================
%  Plots - the same four ideas as in the paper (Fig. 4, 5, 6, 8)
% =========================================================================
if ~exist('results', 'dir')
    mkdir('results');
end

% Plot 1: GDOP and number of satellites with time (paper Fig. 4)
figure;
subplot(2, 1, 1);
plot(gdop_all);
xlabel('Epoch (TOW)'); ylabel('GDOP'); title('GDOP with time');
subplot(2, 1, 2);
plot(nsat_all);
xlabel('Epoch (TOW)'); ylabel('Number of satellites');
title('Number of satellites with time');
saveas(gcf, 'results/fig1_gdop_and_satellites.png');

% Plot 2: True position and the cloud of estimated positions (paper Fig. 5)
% (Plotted as small X / Y offsets in metres, so the cloud can be seen.)
figure;
plot(est_weighted(:, 1) - true_pos(1), est_weighted(:, 2) - true_pos(2), '.');
hold on;
plot(0, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
xlabel('X error (m)'); ylabel('Y error (m)');
title('Estimated positions (dots) and true position (red +)');
legend('Estimated', 'True');
saveas(gcf, 'results/fig2_position_cloud.png');

% Plot 3: Position error with time, simple vs weighted
figure;
plot(error_unweighted);
hold on;
plot(error_weighted);
xlabel('Epoch (TOW)'); ylabel('Position error (m)');
title('Position error: simple ILS vs weighted ILS');
legend('Simple ILS', 'Weighted ILS (C/N0)');
saveas(gcf, 'results/fig3_error_comparison.png');

% Plot 4: Cold start - error falls with every iteration of epoch 1
figure;
semilogy(1:num_iter, first_epoch_error, '-o');
xlabel('Iteration number'); ylabel('Position error (m)');
title('Cold start: convergence in the first epoch');
saveas(gcf, 'results/fig4_cold_start_convergence.png');

fprintf('Plots saved in the results folder.\n');
