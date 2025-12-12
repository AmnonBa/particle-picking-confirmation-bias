function [axang_best, vol2_rotated_best] = findBest3Dalignment(vol1, vol2)
%FINDBEST3DALIGNMENT  Find a 3D rotation that best aligns two volumes.
%
%   [AXANG_BEST, VOL2_ROTATED_BEST] = FINDBEST3DALIGNMENT(VOL1, VOL2)
%   searches over a random grid of rotations in SO(3) and returns the
%   axis–angle parameterization of the rotation that maximizes the linear
%   correlation between VOL1 and the rotated copy of VOL2.
%
%   INPUTS:
%     VOL1 : Reference 3D volume (array of size d x d x d).
%     VOL2 : Volume to be rotated and aligned to VOL1 (same size as VOL1).
%
%   OUTPUTS:
%     AXANG_BEST        : 1x4 axis–angle vector [ax_x, ax_y, ax_z, angle],
%                         in the format used by quat2axang / axang2rotm.
%     VOL2_ROTATED_BEST : VOL2 rotated by the best-found rotation (same
%                         size as VOL1/VOL2), using cubic interpolation and
%                         'crop' mode.
%
%   NOTES:
%     - The search is stochastic: each call draws a new set of random
%       quaternions and evaluates the corresponding rotations.
%     - The number of random rotations (L) can be increased for a finer
%       search at the cost of more computation.
%
%   See also QUAT2AXANG, IMROTATE3, CORR.

    % ---------------------------------------------------------------------
    % Parameters
    % ---------------------------------------------------------------------
    L = 3000;  % number of random rotations to test

    % Preallocate storage
    current_correlation = zeros(L, 1);  % correlation scores
    axang_grid          = zeros(L, 4);  % [axis(1x3), angle] for each trial

    % ---------------------------------------------------------------------
    % Random search over SO(3) via Gaussian quaternions
    % ---------------------------------------------------------------------
    for l = 1:L
        % Draw a random unit quaternion
        quat = randn(1, 4);
        quat = quat / norm(quat, 'fro');   % normalize to unit length

        % Convert to axis–angle representation: [ax_x, ax_y, ax_z, angle]
        axang_grid(l, :) = quat2axang(quat);

        % Rotate VOL2 according to this axis–angle
        vol2_rotated = imrotate3( ...
            vol2, ...
            rad2deg(axang_grid(l, 4)), ...   % angle in degrees
            axang_grid(l, 1:3), ...          % rotation axis
            "cubic", "crop");

        % Compute linear correlation between VOL1 and the rotated VOL2
        % corr(x, y) with column vectors x,y returns a scalar.
        current_correlation(l) = corr(vol1(:), vol2_rotated(:));
    end

    % ---------------------------------------------------------------------
    % Select best rotation and recompute rotated volume
    % ---------------------------------------------------------------------
    [~, max_index] = max(current_correlation);

    axang_best = axang_grid(max_index, :);

    vol2_rotated_best = imrotate3( ...
        vol2, ...
        rad2deg(axang_best(4)), ...
        axang_best(1:3), ...
        "cubic", "crop");

end
