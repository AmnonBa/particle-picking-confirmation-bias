%% =========================================================================
%  Cryo-EM toy example: template-based picking and iterative MAP alignment
% =========================================================================

clear; clc;

%% -------------------------------------------------------------------------
% Paths and data loading
% -------------------------------------------------------------------------

% Get folder of this script and build the path to the assets directory
thisFile  = mfilename('fullpath');
[thisDir, ~, ~] = fileparts(thisFile);
assetsDir = fullfile(thisDir, '..', 'assets');

% Load volumes
emdb_2660 = load(fullfile(assetsDir, 'S80_ribosome.mat'));
emdb_2984 = load(fullfile(assetsDir, 'emdb_2984.mat'));

%% -------------------------------------------------------------------------
% Basic parameters and volume preprocessing
% -------------------------------------------------------------------------

d = 36;  % Target side length for the cubic volumes

% "Signal" volume vol_x from emdb_2984
vol_x = squeeze(emdb_2984.volume(1,:,:,:));       % take first volume
vol_x = imresize3(double(vol_x), [d,d,d]);        % resize to d x d x d
vol_x = imrotate3(vol_x, 90, [0,1,1], 'cubic', 'crop');
vol_x = vol_x / norm(vol_x, 'fro');               % Frobenius normalization

% "Reference" volume vol_y from emdb_2660
vol_y = squeeze(emdb_2660.original_vol(1,:,:,:)); % take first volume
vol_y = imresize3(double(vol_y), [d,d,d]);        % resize to d x d x d
vol_y = imrotate3(vol_y, 300, [0,0,1], 'cubic', 'crop');
vol_y = vol_y / norm(vol_y, 'fro');               % Frobenius normalization

%% -------------------------------------------------------------------------
% Parameters for particle picking
% -------------------------------------------------------------------------

N         = 4e6;       % number of noise samples to draw
L_pick    = 50;        % number of random orientations for picking templates
maxParticles = 2e4;    % cap on number of picked particles
threshold = 3.0;       % picking threshold

% Storage for picking templates (rotated versions of vol_x)
grid_rotation_axis_pick   = zeros(L_pick,3);
grid_rotation_angle_pick  = zeros(L_pick,1);
grid_rotation_matrix_pick = zeros(3,3,L_pick);
grid_inverse_rotation_matrix_pick = zeros(3,3,L_pick);
vol_templates_pick        = zeros(d,d,d,L_pick);

%% -------------------------------------------------------------------------
% Create SO(3) grid for picking (random quaternion-based rotations)
% -------------------------------------------------------------------------

for l = 1:L_pick
    quat = randn(1,4);
    quat = quat / norm(quat,'fro');
    axang = quat2axang(quat);                  % [axis(1:3), angle]
    grid_rotation_axis_pick(l,:)  = axang(1:3);
    grid_rotation_angle_pick(l)   = axang(4);
    grid_rotation_matrix_pick(:,:,l)        = axang2rotm([ grid_rotation_axis_pick(l,:),  grid_rotation_angle_pick(l)]);
    grid_inverse_rotation_matrix_pick(:,:,l) = axang2rotm([ grid_rotation_axis_pick(l,:), -grid_rotation_angle_pick(l)]);

    % Precompute rotated templates for picking
    vol_templates_pick(:,:,:,l) = imrotate3( ...
        vol_x, ...
        rad2deg(grid_rotation_angle_pick(l)), ...
        grid_rotation_axis_pick(l,:), ...
        "cubic", "crop");
end

%% -------------------------------------------------------------------------
% Particle picking based on template matching
% -------------------------------------------------------------------------

particles  = zeros(d,d,d,maxParticles);
nParticles = 0;

for i = 1:N
    if nParticles >= maxParticles
        break;
    end

    noise = randn(d, d, d);

    % Correlation of noise with each template
    currentCorr = sum(noise .* vol_templates_pick, [1,2,3]);  % 1 x 1 x 1 x L_pick
    currentCorr = squeeze(currentCorr);                       % L_pick x 1

    % Pick if correlation exceeds threshold
    if max(currentCorr) > threshold
        nParticles = nParticles + 1;
        particles(:,:,:,nParticles) = noise;
    end
end

fprintf('Picked %d particles (out of %d noise realizations).\n', nParticles, N);

%% -------------------------------------------------------------------------
% Iterative MAP / MMSE refinement on picked particles
% -------------------------------------------------------------------------

% NOTE: The code below currently only uses the MAP-like hard assignment.
%       The MMSE block is left for future use (set useMMSE = true to explore).

useMMSE = false;

% Number of random rotations per iteration for the reconstruction grid
L_grid = 300;

TT  = 100;     % max number of iterations
eps = 1e-6;    % convergence tolerance

% Initialize the reconstruction volumes
x_MAP_t  = randn(d,d,d);
x_MMSE_t = randn(d,d,d);

% Preallocation for templates as function of current x_MAP_t / x_MMSE_t
vol_templates_MAP  = zeros(d,d,d,L_grid);
vol_templates_MMSE = zeros(d,d,d,L_grid);

for tt = 1:TT
    fprintf('Iteration %d / %d\n', tt, TT);

    % ---------------------------------------------------------------------
    % Step 1: generate random SO(3) grid for this iteration
    % ---------------------------------------------------------------------
    grid_rotation_axis2   = zeros(L_grid,3);
    grid_rotation_angle2  = zeros(L_grid,1);
    grid_rotation_matrix2 = zeros(3,3,L_grid);
    grid_inverse_rotation_matrix2 = zeros(3,3,L_grid);

    parfor l = 1:L_grid
        quat = randn(1,4);
        quat = quat / norm(quat,'fro');
        axang = quat2axang(quat);
        grid_rotation_axis2(l,:)  = axang(1:3);
        grid_rotation_angle2(l)   = axang(4);
        grid_rotation_matrix2(:,:,l)        = axang2rotm([ grid_rotation_axis2(l,:),  grid_rotation_angle2(l)]);
        grid_inverse_rotation_matrix2(:,:,l) = axang2rotm([ grid_rotation_axis2(l,:), -grid_rotation_angle2(l)]);
    end

    % ---------------------------------------------------------------------
    % Step 2: build rotated templates of current estimates
    % ---------------------------------------------------------------------
    for l = 1:L_grid
        vol_templates_MAP(:,:,:,l) = imrotate3( ...
            x_MAP_t, ...
            rad2deg(grid_rotation_angle2(l)), ...
            grid_rotation_axis2(l,:), ...
            "cubic", "crop");

        if useMMSE
            vol_templates_MMSE(:,:,:,l) = imrotate3( ...
                x_MMSE_t, ...
                rad2deg(grid_rotation_angle2(l)), ...
                grid_rotation_axis2(l,:), ...
                "cubic", "crop");
        end
    end

    % ---------------------------------------------------------------------
    % Step 3: loop over particles and update MAP/MMSE estimates
    % ---------------------------------------------------------------------
    x_MAP_next  = zeros(d,d,d);
    x_MMSE_next = zeros(d,d,d);

    % For simplicity of accumulation, use a regular for-loop (not parfor)
    for i = 1:nParticles
        y = particles(:,:,:,i);

        % ---------------------- MAP estimator -----------------------------
        currentCorr = sum(y .* vol_templates_MAP, [1,2,3]);  % 1x1x1xL_grid
        currentCorr = squeeze(currentCorr);                  % L_grid x 1

        [~, max_index] = max(currentCorr);

        % Undo the selected rotation (MAP orientation)
        MAP_volume_rotated = imrotate3( ...
            y, ...
            -rad2deg(grid_rotation_angle2(max_index)), ...
            grid_rotation_axis2(max_index,:), ...
            "cubic", "crop");

        x_MAP_next = x_MAP_next + MAP_volume_rotated;

        % ---------------------- MMSE estimator (optional) -----------------
        if useMMSE
            currentCorr_MMSE = sum(y .* vol_templates_MMSE, [1,2,3]);
            currentCorr_MMSE = squeeze(currentCorr_MMSE);

            sigma   = 1;
            exps    = currentCorr_MMSE / sigma^2;
            maxExp  = max(exps);
            w       = exp(exps - maxExp);
            w       = w / sum(w);   % normalized weights

            % Weighted average rotation matrix in SO(3), then project
            current_MMSE_R = zeros(3,3);
            for r = 1:L_grid
                current_MMSE_R = current_MMSE_R + w(r) * grid_inverse_rotation_matrix2(:,:,r);
            end

            [U,S,Vh] = svd(current_MMSE_R);
            if det(U*Vh') < 0
                U(:,2) = -U(:,2);
            end
            R_MMSE = U*Vh';

            axang2 = rotm2axang(R_MMSE);
            x_MMSE_next = x_MMSE_next + imrotate3( ...
                y, ...
                rad2deg(axang2(4)), ...
                axang2(1:3), ...
                "cubic", ...
                "crop");
        end
    end

    % ---------------------------------------------------------------------
    % Step 4: check convergence
    % ---------------------------------------------------------------------
    x_MAP_next  = x_MAP_next  / nParticles;
    x_MMSE_next = x_MMSE_next / max(nParticles,1);

    diff_MAP  = norm(x_MAP_t  - x_MAP_next,  'fro');
    diff_MMSE = norm(x_MMSE_t - x_MMSE_next, 'fro');

    fprintf('  MAP  diff from previous iteration: %4.3e\n', diff_MAP);
    if useMMSE
        fprintf('  MMSE diff from previous iteration: %4.3e\n', diff_MMSE);
    end

    if useMMSE
        if (diff_MAP < eps) && (diff_MMSE < eps)
            fprintf('Converged (MAP + MMSE).\n');
            break;
        end
    else
        if (diff_MAP < eps)
            fprintf('Converged (MAP only).\n');
            break;
        end
    end

    % ---------------------------------------------------------------------
    % Step 5: update current estimates
    % ---------------------------------------------------------------------
    x_MAP_t  = x_MAP_next;
    x_MMSE_t = x_MMSE_next;
end

%% -------------------------------------------------------------------------
% Final alignment to ground truth for visualization / evaluation
% -------------------------------------------------------------------------

[~, aligned_x_MAP_t]  = findBest3Dalignment(vol_x, x_MAP_t);
[~, aligned_x_MMSE_t] = findBest3Dalignment(vol_y, x_MMSE_t);

% You can now visualize aligned_x_MAP_t / aligned_x_MMSE_t as needed.
