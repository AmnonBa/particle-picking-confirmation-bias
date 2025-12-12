%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Script: simulate_template_matching_and_2D_classification.m
%
% This script:
%   1. Loads two 3D EM volumes (one as “ground truth” for projections,
%      one as the source for template projections).
%   2. Generates a small set of random projections from vol_x
%      (these serve as “true particles”).
%   3. Constructs a bank of 2D projection templates from vol_y using
%      random SO(3) rotations.
%   4. Simulates noisy micrographs with non-overlapping embedded particles.
%   5. Runs a particle picker based on template matching.
%   6. Flattens and saves the extracted particles.
%   7. Runs K-means (and optionally GMM-EM) on the extracted particles.
%   8. Visualizes templates and cluster centers.
%
% Requirements:
%   - Files:
%       assets/S80_ribosome.mat
%       assets/emdb_2984.mat
%     located relative to this script in ../assets (or adjust below).
%   - Helper function:
%       PickParticlesByTemplatesMatching.m
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% ------------------------------------------------------------------------
% Simulation parameters
% -------------------------------------------------------------------------
N_total_candidates      = 100e6;   % Conceptual total # of candidate patches (not directly simulated)
NN_true_projections     = 50;      % # of distinct true projection directions
maxParticles            = 200e3;   % Max number of extracted particles to keep
d                       = 36;      % Particle size (d x d); smaller d => fewer particles needed
L_templates             = 100;     % # of projection directions for template bank
generatePureNoise       = false;   % If true: no signal is embedded, only noise
threshold               = 4;       % Cross-correlation threshold for picking

% Micrograph simulation parameters
nMicrographs            = 10;
nRows                   = 2048;
nCols                   = 2048;
nTrueParticlesPerMicrograph = 200;
nBatches                = 100;     % Micrographs are generated in batches

% Classification parameters
L_classes               = 20;      % # of clusters for K-means / GMM

%% ------------------------------------------------------------------------
% Load volumes and preprocess
% -------------------------------------------------------------------------

% Robust path handling: assumes this script is in a subfolder under project root,
% and the .mat files are in ../assets relative to this script.
thisFileDir = fileparts(mfilename('fullpath'));
assetsDir   = fullfile(thisFileDir, '..', 'assets');

emdb_2660 = load(fullfile(assetsDir, 'S80_ribosome.mat'));
emdb_2984 = load(fullfile(assetsDir, 'emdb_2984.mat'));

% Volume used to generate "true" particles (vol_x)
vol_x = squeeze(emdb_2984.volume(1, :, :, :));
vol_x = imresize3(double(vol_x), [d, d, d]);
vol_x = imrotate3(vol_x, 90, [0, 1, 1], 'cubic', 'crop');
vol_x = vol_x / norm(vol_x, 'fro');

% Volume used to generate template projections (vol_y)
vol_y = squeeze(emdb_2660.original_vol(1, 31:220, 31:220, 31:220));
vol_y = imresize3(double(vol_y), [d, d, d]);
vol_y = imrotate3(vol_y, 300, [0, 0, 1], 'cubic', 'crop');
vol_y = vol_y / norm(vol_y, 'fro');

%% ------------------------------------------------------------------------
% Generate a set of true random projections from vol_x
% -------------------------------------------------------------------------
rotation_axis_true = zeros(NN_true_projections, 3);
rotation_angle_true = zeros(NN_true_projections, 1);
true_projection = zeros(NN_true_projections, d, d);

for i = 1:NN_true_projections
    % Random unit quaternion
    quat = randn(1, 4);
    quat = quat / norm(quat, 'fro');
    axang = quat2axang(quat);                 % [axis(1:3), angle]

    rotation_axis_true(i, :) = axang(1:3);
    rotation_angle_true(i)   = axang(4);

    % Rotate vol_x and project along z to get a 2D template
    y = imrotate3(vol_x, rad2deg(rotation_angle_true(i)), ...
                  rotation_axis_true(i, :), "cubic", "crop");
    y = sum(y, 3);                            % simple line-integral projection
    y = y / norm(y, 'fro');                   % normalize the projection
    true_projection(i, :, :) = y;
end

%% ------------------------------------------------------------------------
% Construct template bank from vol_y using random SO(3) rotations
% -------------------------------------------------------------------------
grid_rotation_axis  = zeros(L_templates, 3);
grid_rotation_angle = zeros(L_templates, 1);
grid_rotation_matrix        = zeros(3, 3, L_templates);
grid_inverse_rotation_matrix = zeros(3, 3, L_templates);

templates = zeros(L_templates, d, d);

for l = 1:L_templates
    % Random unit quaternion
    quat = randn(1, 4);
    quat = quat / norm(quat, 'fro');
    axang = quat2axang(quat);

    grid_rotation_axis(l, :)  = axang(1:3);
    grid_rotation_angle(l)    = axang(4);
    grid_rotation_matrix(:, :, l)        = axang2rotm([grid_rotation_axis(l, :),  grid_rotation_angle(l)]);
    grid_inverse_rotation_matrix(:, :, l) = axang2rotm([grid_rotation_axis(l, :), -grid_rotation_angle(l)]);

    % Rotate vol_y and project along z to construct 2D template
    y = imrotate3(vol_y, rad2deg(grid_rotation_angle(l)), ...
                  grid_rotation_axis(l, :), "cubic", "crop");
    y = sum(y, 3);
    y = y / norm(y, 'fro');                  % normalize the template
    templates(l, :, :) = y;
end

%% ------------------------------------------------------------------------
% Generate noisy micrographs and embed true particles (no overlap)
% -------------------------------------------------------------------------
maxParticlesCurr = maxParticles;
nParticles       = 0;
extractedParticles = zeros(maxParticles, d, d);

fprintf(['Executing particle picking based on template matching with %d ' ...
         'micrographs, maxParticles: %d, and threshold: %g\n'], ...
         nMicrographs, maxParticlesCurr, threshold);

for tt = 1:nBatches

    % Start each batch as pure noise micrographs
    micrographs = randn(nMicrographs, nRows, nCols);

    if ~generatePureNoise
        for i = 1:nMicrographs
            % Track used locations to avoid overlapping planted particles
            usedLocations = false(nRows - d + 1, nCols - d + 1);

            for j = 1:nTrueParticlesPerMicrograph
                % Sample a random non-overlapping location
                while true
                    row = randi([1, nRows - d + 1]);
                    col = randi([1, nCols - d + 1]);

                    if ~usedLocations(row, col)
                        % Mark the d x d region as used
                        usedLocations(row:row + d - 1, col:col + d - 1) = true;
                        break;
                    end
                end

                % Embed a (scaled) true projection plus local noise
                chosen_idx = randi(NN_true_projections);
                patch_signal = squeeze(true_projection(chosen_idx, :, :));
                micrographs(i, row:row + d - 1, col:col + d - 1) = ...
                    7 * patch_signal + randn(d, d);
            end
        end
    end

    %% --------------------------------------------------------------------
    % Run the particle picker based on template matching
    % ---------------------------------------------------------------------
    [extractedParticlesCurr, nParticlesCurr] = ...
        PickParticlesByTemplatesMatching(micrographs, templates, threshold, maxParticlesCurr);

    extractedParticles(nParticles + 1 : nParticles + nParticlesCurr, :, :) = ...
        extractedParticlesCurr(1:nParticlesCurr, :, :);

    nParticles       = nParticles + nParticlesCurr;
    maxParticlesCurr = maxParticles - nParticles;

    fprintf(['Completed particle picking batch %d. ' ...
             'New particles: %d. Total collected so far: %d\n'], ...
             tt, nParticlesCurr, nParticles);

    if nParticles >= maxParticles
        break;
    end
end

fprintf('Completed the particle picking stage.\n');

%% ------------------------------------------------------------------------
% Flatten the extracted particles into 1D for clustering
% -------------------------------------------------------------------------
particles1D = zeros(nParticles, d^2);

for i = 1:nParticles
    currParticle = squeeze(extractedParticles(i, :, :));
    particles1D(i, :) = currParticle(:);
end

%% ------------------------------------------------------------------------
% Save particles in .mat format (centered per particle)
% -------------------------------------------------------------------------
particles2D = zeros(nParticles, d, d);

for i = 1:nParticles
    img = reshape(particles1D(i, :), [d, d]);
    img = img - mean(img, 'all');
    particles2D(i, :, :) = img;
end

save('unlabeledParticles.mat', 'particles2D', 'nParticles', '-v7.3');
fprintf('Saved %d extracted particles to unlabeledParticles5.mat\n', nParticles);

%% ------------------------------------------------------------------------
% Run K-means (and optionally GMM-EM) to estimate centroids
% -------------------------------------------------------------------------
fprintf('Run 2D classification based on K-means (%d clusters)\n', L_classes);
[idx_kmeans, C_kmeans] = kmeans(particles1D(1:nParticles-1, :), ...
                                L_classes, 'MaxIter', 100);
fprintf('Completed K-means.\n');

fprintf('Run 2D classification based on GMM-EM (OPTIONAL block is disabled)\n');
options = statset('Display', 'iter', 'MaxIter', 100);

% NOTE:
% The following GMM block is currently disabled (if 0). Enable by changing
% to "if 1" if you want to fit a GMM. Be aware this may be computationally
% heavy for large nParticles.
if 0
    GMModel = fitgmdist(10 * particles1D(1:nParticles-1, :), ...
                        L_classes, ...
                        'RegularizationValue', 2, ...
                        'Options', options, ...
                        'CovarianceType', 'diagonal', ...
                        'SharedCovariance', true);
    fprintf('Completed GMM-EM.\n');
end

%% ------------------------------------------------------------------------
% Display the results
% -------------------------------------------------------------------------

% 1) Display the initial templates
figure(3); clf;
sgtitle('Initial templates (projections from vol\_y)');
for i = 1:L_templates
    subplot(L_templates/5, 5, i);
    imshow(squeeze(templates(i, 1:d, 1:d)), []);
    axis off;
end

% 2) Display the K-means centroids
figure(4); clf;
sgtitle('K-means centroids');
for i = 1:L_classes
    subplot(L_classes/10, 10, i);
    x = reshape(C_kmeans(i, :), [d, d]);
    imshow(x(1:d, 1:d), []);
    axis off;
end

% 3) Display the GMM-EM means (if GMM was fitted)
if exist('GMModel', 'var')
    figure(6); clf;
    sgtitle('GMM-EM component means');
    for i = 1:L_classes
        subplot(L_classes/5, 5, i);
        x = reshape(GMModel.mu(i, :), [d, d]);
        imshow(x(1:d, 1:d), []);
        axis off;
    end
end
