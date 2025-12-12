%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Portrait-based GMM / K-means experiment
%
% - Load portraits of famous physicists from ../assets/
% - Convert to lightness, downsample, normalize, and flatten to create a
%   bank of "templates".
% - Generate Gaussian noise samples and keep those whose correlations with
%   at least one template exceed a threshold ("particle picking").
% - Cluster the picked noise samples via k-means and GMM-EM.
% - Visualize:
%     * Original templates
%     * k-means centroids
%     * Class-averaged particles (from labels / idx)
%     * GMM means
%
% REQUIREMENTS:
%   - The images must exist under: ..\assets\ (relative to this script)
%   - A function rgb2lightness.m must be on the path.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear; clc;

%% ------------------------------------------------------------------------
% 1. Load portrait images from ../assets/
% -------------------------------------------------------------------------
assetsDir = fullfile('..', 'assets');

imgFiles = { ...
    'albert-einstein.jpg', ...   % AA
    'Feynman.jpg',       ...     % BB
    'Newton3.jpg',       ...     % CC
    'Bohr2.jpg',         ...     % DD
    'Curie.jpg',         ...     % EE
    'Galilleli.jpg',     ...     % FF  (keep original spelling as in files)
    'Dirac.jpg',         ...     % GG
    'Plank.jpg',         ...     % HH
    'Maxwell.jpg',       ...     % II
    'Boltzman.jpg',      ...     % JJ
    'Neuman2.jpg',       ...     % KK
    'Reimann.jpg'        ...     % LL
};

nTemplates = numel(imgFiles);   % number of portrait templates

% Target spatial resolution (L x L) for each portrait
L = 50;

% Matrix to store processed templates, flattened as row vectors
templatesVec = zeros(nTemplates, L^2);

for k = 1:nTemplates
    % Read image
    I = imread(fullfile(assetsDir, imgFiles{k}));
    
    % Convert to "lightness" (user-provided helper function)
    lightness = rgb2lightness(I);
    lightness = double(lightness);
    
    % Resize to L x L
    P = imresize(lightness, [L, L]);
    
    % Remove mean and normalize (Frobenius norm)
    P = P - mean(P, 'all');
    P = P / norm(P, 'fro');
    
    % Store as a row vector
    templatesVec(k, :) = P(:).';
end

% For convenience, keep a 3D version (nTemplates x L x L) for plotting
templatesImg = reshape(templatesVec, [nTemplates, L, L]);

%% ------------------------------------------------------------------------
% 2. Generate noise particles via template-matching "picking"
% -------------------------------------------------------------------------
% N is the total number of candidate noise samples
N           = 100e6;          % Very large; reduce for quick tests (e.g. 1e5)
nClasses    = nTemplates;     % Number of classes / components (use all templates)
maxParticles = 50000;         % Maximum number of picked "particles"

particles     = zeros(maxParticles, L^2);  % picked noise samples
chosenClass   = zeros(maxParticles, 1);    % which template was "responsible"
nParticles    = 0;                         % current count

% Threshold per template (can be made non-uniform if desired)
Threshold = 3.2 * ones(nClasses, 1);

fprintf('Starting particle picking: N = %.0e candidates, maxParticles = %d\n', N, maxParticles);

for i = 1:N
    if nParticles >= maxParticles
        break;
    end
    
    % Draw a pure-noise "particle"
    noise = randn(1, L^2);
    
    % Correlation with each template
    currentCorrelation = zeros(nClasses, 1);
    for r = 1:nClasses
        currentCorrelation(r) = sum(templatesVec(r, :) .* noise);
        % alternative (distance) version was commented out in original code
        % currentCorrelation(r) = norm(templatesVec(r,:) - noise, 'fro');
    end
    
    % Check if any template exceeds its threshold
    aboveThresh = (currentCorrelation > Threshold);
    if any(aboveThresh)
        % (Optional) you can check if more than one template exceeds threshold
        if sum(aboveThresh) > 1
            % could log / inspect ambiguous cases here
        end
        
        % Assign to the template with maximum correlation
        [~, maxIndex] = max(currentCorrelation);
        
        nParticles             = nParticles + 1;
        particles(nParticles,:) = noise;
        chosenClass(nParticles) = maxIndex;
    end
end

fprintf('Particle picking complete. Collected %d particles.\n', nParticles);

% Truncate arrays to actual number of particles
particles   = particles(1:nParticles, :);
chosenClass = chosenClass(1:nParticles);

%% ------------------------------------------------------------------------
% 3. (Optional) Heuristic initialization via low-correlation points
% -------------------------------------------------------------------------
% Compute a similarity matrix (correlation) on a small subset of particles
nPointsForInit = min(700, nParticles);
cov_mat        = zeros(nPointsForInit);

for i = 1:nPointsForInit
    for j = 1:nPointsForInit
        cov_mat(i, j) = corr(particles(i, :)', particles(j, :)');
    end
end

% Greedy farthest-first selection based on (low) maximum correlation
initialPoints       = zeros(nClasses + 2, 1);
initialPoints(1)    = 1;

for k = 2:(nClasses + 2)
    minScore   = Inf;
    nextIndex  = 1;
    
    for i = 1:nPointsForInit
        % collect correlations to previously selected points (within window)
        prevIdxStart  = max(1, k - nClasses);
        prevIdxEnd    = k - 1;
        prevPoints    = initialPoints(prevIdxStart:prevIdxEnd);
        prevPoints    = prevPoints(prevPoints > 0);
        
        if isempty(prevPoints)
            continue;
        end
        
        corrVals = cov_mat(i, prevPoints);
        % Heuristic: use the minimum of the maximum correlation
        score = min(max(corrVals));
        
        if score < minScore
            minScore  = score;
            nextIndex = i;
        end
    end
    
    initialPoints(k) = nextIndex;
end

% NOTE: the k-means below uses standard MATLAB initialization; if you want
% to use the custom initialization, uncomment and adapt the 'Start' option.

%% ------------------------------------------------------------------------
% 4. Run k-means and GMM-EM on the picked particles
% -------------------------------------------------------------------------
fprintf('Running k-means clustering with %d classes...\n', nClasses);
[idx, C] = kmeans(particles(1:nParticles-1, :), nClasses, ...
                  'MaxIter', 100);
fprintf('k-means completed.\n');

fprintf('Running GMM-EM with %d components...\n', nClasses);
options = statset('Display', 'iter', 'MaxIter', 50);
GMModel = fitgmdist(particles(1:nParticles-1, :), nClasses, ...
    'RegularizationValue', 0.1, ...
    'Options', options, ...
    'CovarianceType', 'diagonal', ...
    'SharedCovariance', true);
fprintf('GMM-EM completed.\n');

%% ------------------------------------------------------------------------
% 5. Visualizations
% -------------------------------------------------------------------------

% (a) Original templates (portraits)
figure(1); clf;
for i = 1:nClasses
    subplot(ceil(nClasses/5), 5, i);
    x = squeeze(templatesImg(i, :, :));
    imshow(x, []);
    title(sprintf('Template %d', i));
end
sgtitle('Original templates');

% (b) Initial templates used in the picking (same as templatesVec)
figure(2); clf;
for i = 1:nClasses
    subplot(ceil(nClasses/5), 5, i);
    x = reshape(templatesVec(i, :), [L, L]);
    imshow(x, []);
    title(sprintf('InitialGuess %d', i));
end
sgtitle('Initial templates for picking');

% (c) k-means centroids
figure(3); clf;
for i = 1:nClasses
    subplot(ceil(nClasses/5), 5, i);
    x = reshape(C(i, :), [L, L]);
    imshow(x, []);
    title(sprintf('K-means %d', i));
end
sgtitle('K-means centroids');

% (d) Sum (or mean) of particles assigned to each class via k-means labels
figure(4); clf;
for i = 1:nClasses
    subplot(ceil(nClasses/5), 5, i);
    classParticles = particles(idx == i, :);
    if ~isempty(classParticles)
        x = reshape(sum(classParticles, 1), [L, L]);   % sum
        % x = reshape(mean(classParticles,1), [L,L]);  % or mean
        imshow(x, []);
    else
        imshow(zeros(L, L), []);
    end
    title(sprintf('K-means class %d avg', i));
end
sgtitle('Class-wise sums of particles (k-means labels)');

% (e) GMM component means
figure(5); clf;
for i = 1:nClasses
    subplot(ceil(nClasses/5), 5, i);
    x = reshape(GMModel.mu(i, :), [L, L]);
    imshow(x, []);
    title(sprintf('GMM mean %d', i));
end
sgtitle('GMM component means');

% (f) Sums of particles by the "true" picked class (chosenClass)
figure(6); clf;
for i = 1:nClasses
    subplot(ceil(nClasses/5), 5, i);
    classParticles = particles(chosenClass == i, :);
    if ~isempty(classParticles)
        x = reshape(sum(classParticles, 1), [L, L]);
        imshow(x, []);
    else
        imshow(zeros(L, L), []);
    end
    title(sprintf('Picked class %d sum', i));
end
sgtitle('Class-wise sums of particles (template that picked them)');
