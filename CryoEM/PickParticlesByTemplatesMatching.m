function [extractedParticles, nParticles] = PickParticlesByTemplatesMatching(micrographs, templates, threshold, maxParticles)
%PICKPARTICLESBYTEMPLATESMATCHING
%   Extract particles from micrographs by template-based cross-correlation.
%
%   INPUTS
%   ------
%   micrographs : [nMicrographs x nRows x nCols] array
%       Stack of 2D micrographs (one per slice along the first dimension).
%
%   templates   : [nTemplates x d x d] array
%       Stack of 2D templates, each of size d x d (already normalized if desired).
%
%   threshold   : scalar
%       Correlation threshold. Any location whose maximum template correlation
%       exceeds this value is considered a candidate particle.
%
%   maxParticles : integer
%       Maximum number of particles to extract in total across all micrographs.
%
%   OUTPUTS
%   -------
%   extractedParticles : [maxParticles x d x d] array
%       Extracted particle patches (only the first nParticles are valid).
%
%   nParticles : integer
%       Actual number of particles extracted (<= maxParticles).
%
%   NOTES
%   -----
%   - For each micrograph, we compute a correlation map with all templates and
%     keep the maximum correlation at each pixel.
%   - All candidate locations above the threshold are sorted by correlation value
%     (highest first).
%   - We then extract a d x d patch around each candidate location, enforcing
%     a minimum separation (via `permittedOverlap`) between particles to avoid
%     overlaps.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% ------------------------------------------------------------------------
% Extract basic dimensions
% -------------------------------------------------------------------------
[nMicrographs, nRows, nCols] = size(micrographs);
[nTemplates, d, ~]          = size(templates);

%% ------------------------------------------------------------------------
% Initialize output array and counters
% -------------------------------------------------------------------------
extractedParticles = zeros(maxParticles, d, d);
nParticles         = 0;              % number of particles actually collected

% Patch offsets relative to the correlation-peak location
rowOffset = floor(d / 2);
colOffset = floor(d / 2);

% Number of pixels allowed to overlap around an already-used patch
permittedOverlap = 4;

%% ------------------------------------------------------------------------
% Iterate over micrographs and perform template matching
% -------------------------------------------------------------------------
for j = 1:nMicrographs
    currentMicrograph = squeeze(micrographs(j, :, :));
    fprintf('Current micrograph: %d. Particles collected so far in this batch: %d\n', ...
            j, nParticles);

    % If we already reached the maximum allowed number of particles, stop
    if nParticles >= maxParticles
        break;
    end

    % Initialize correlation map for this micrograph
    correlationMap = -Inf(nRows, nCols);

    % Track used locations (center of patches) to avoid too much overlap
    usedLocations = false(nRows, nCols);

    % -------------------------------------------------------------
    % Compute the maximum correlation over all templates
    % -------------------------------------------------------------
    for i = 1:nTemplates
        % filter2 performs correlation (up to a flip) between template and image
        currCorrelationMap = filter2(squeeze(templates(i, :, :)), currentMicrograph);
        correlationMap = max(currCorrelationMap, correlationMap);
    end

    % -------------------------------------------------------------
    % Find all positions where correlation exceeds the threshold,
    % and sort them by correlation value (highest first).
    % -------------------------------------------------------------
    validIndices = find(correlationMap >= threshold);
    if isempty(validIndices)
        continue;  % nothing above threshold in this micrograph
    end

    validValues          = correlationMap(validIndices);
    [~, sortedOrder]     = sort(validValues, 'descend');
    sortedLinearIndices  = validIndices(sortedOrder);
    [rows, cols]         = ind2sub(size(correlationMap), sortedLinearIndices);

    % -------------------------------------------------------------
    % Extract d x d patches around candidate peaks, enforcing
    % non-overlap (up to `permittedOverlap` pixels).
    % -------------------------------------------------------------
    for k = 1:length(rows)

        if nParticles >= maxParticles
            break;
        end

        % Center of the patch
        r_center = rows(k);
        c_center = cols(k);

        % Top-left index of the candidate patch
        r = r_center - rowOffset;
        c = c_center - colOffset;

        % Reject if the patch would go out of bounds (with margin for overlap mask)
        if (r + d - 1 > nRows - permittedOverlap) || ...
           (c + d - 1 > nCols - permittedOverlap) || ...
           (r < permittedOverlap + 1) || ...
           (c < permittedOverlap + 1)
            continue;
        end

        % Valid (clipped) patch coordinates
        rStart = r;
        cStart = c;
        rEnd   = r + d - 1;
        cEnd   = c + d - 1;

        % Region for overlap checking: we extend the patch by permittedOverlap
        rStartChk = rStart - permittedOverlap;
        cStartChk = cStart - permittedOverlap;
        rEndChk   = rEnd   + permittedOverlap;
        cEndChk   = cEnd   + permittedOverlap;

        % At this point, rStartChk, ..., cEndChk are guaranteed to be in bounds
        % because of the earlier boundary checks.

        % Check whether this candidate overlaps any previously accepted patch
        usedLocationsFocus = usedLocations(rStartChk:rEndChk, cStartChk:cEndChk);
        if any(usedLocationsFocus(:))
            continue;
        end

        % Accept this patch as a new particle
        nParticles = nParticles + 1;
        extractedParticles(nParticles, :, :) = currentMicrograph(rStart:rEnd, cStart:cEnd);

        % Mark neighborhood as used to prevent future overlap
        usedLocations(rStartChk:rEndChk, cStartChk:cEndChk) = true;
    end
end

end
