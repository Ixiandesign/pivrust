function run_pivlab(pivlab, what, bench, results, chosen)
% PIVlab 3.14.1 on the cases of prepare.py, its functions called as in its example for the command line.
%
%   matlab -batch "run_pivlab('PIVLAB', 'fields', 'BENCH', 'RESULTS')"
%   matlab -batch "run_pivlab('PIVLAB', 'ensemble', 'BENCH', 'RESULTS', {'channel_clean'})"
%   matlab -batch "run_pivlab('PIVLAB', 'speed', 'BENCH', 'RESULTS')"
%
% The three levels of its correlation robustness with the preprocessing of that example (contrast enhancement), and optical flow.
if nargin < 5, chosen = {}; end
addpath(pivlab);
cases = jsondecode(fileread(fullfile(bench, 'cases.json')));
settings = {'standard', 'high', 'extreme', 'optical flow'};
addpath(genpath(fullfile(pivlab, 'OptimizationSolvers')));
quiet = fullfile(fileparts(mfilename('fullpath')), 'pivlab_quiet');
addpath(quiet);
names = fieldnames(cases);
only = split(string(getenv('ONLY')), ';');
if any(only ~= ""), settings = settings(ismember(settings, only)); end
if strcmp(what, 'fields')
    if isempty(gcp('nocreate')), parpool('Processes', 6); end
    for s = 1:numel(settings)
        for c = 1:numel(names)
            name = names{c};
            if ~isempty(chosen) && ~any(strcmp(chosen, name)), continue, end
            if isempty(chosen) && startsWith(name, {'speed', 'channel'}), continue, end
            % optical flow would take days for the larger images
            if startsWith(settings{s}, 'optical') && ~startsWith(name, {'cai', 'standard'}), continue, end
            folder = fullfile(results, 'fields', 'PIVlab', settings{s}, name);
            if ~isfolder(folder), mkdir(folder); end
            windows = cases.(name).windows';
            setting = settings{s};
            if startsWith(setting, 'optical'), matrices(pivlab); end
            count = numel(cases.(name).names);
            started = tic;
            parfor k = 1:count
                [x, y, u, v] = one(fullfile(bench, name), k, windows, setting);
                write(fullfile(folder, sprintf('%05d.mat', k)), x, y, u, v);
            end
            fprintf('PIVlab %s %s %d pairs %.1f s\n', setting, name, count, toc(started));
        end
    end
    return
end
if strcmp(what, 'ensemble')
    for c = 1:numel(chosen)
        count = numel(cases.(chosen{c}).names);
        files = cell(2 * count, 1);
        for k = 1:count
            for n = 1:2, files{2 * k - 2 + n} = fullfile(bench, chosen{c}, sprintf('B%05d_%s.tif', k, char('A' + n - 1))); end
        end
        started = tic;
        [x, y, u, v] = piv.piv_FFTensemble('filepath', files, 'interrogationarea', 64, 'step', 32, 'passes', 3, 'int2', 32, ...
            'int3', 16, 'imdeform', '*linear', 'clahe', 1, 'clahesize', 64);
        [u, v] = postproc.PIVlab_postproc('u', u, 'v', v, 'valid_vel', [-50; 50; -50; 50], 'do_stdev_check', 1, 'stdthresh', 7, ...
            'do_local_median', 1, 'neigh_thresh', 3);
        [u, v] = deal(misc.inpaint_nans(u, 4), misc.inpaint_nans(v, 4));
        folder = fullfile(results, 'ensemble', 'PIVlab', 'default', chosen{c});
        if ~isfolder(folder), mkdir(folder); end
        write(fullfile(folder, '00001.mat'), x - 1.5, y - 1.5, u, v);
        fprintf('PIVlab %s ensemble of %d pairs %.1f s\n', chosen{c}, count, toc(started));
    end
    return
end
images = {'1 MP', 'speed_1mp', 48; '4 MP', 'channel_clean', 48; '256 px', 'cai_SQG', 18};
% as many workers as MATLAB starts by itself
n = parcluster('Processes').NumWorkers;
ways = {'standard', 1; 'standard', n; 'high', n; 'extreme', n; 'optical flow', n};
quick = ~isempty(getenv('QUICK'));
if quick, ways = ways([1, 2, end], :); end
% ONLY="extreme;optical flow" runs only these settings
only = getenv('ONLY');
if ~isempty(only), ways = ways(ismember(ways(:, 1), strsplit(only, ';')), :); end
for w = 1:size(ways, 1)
    [setting, n] = ways{w, :};
    delete(gcp('nocreate'));
    if n > 1, parpool('Processes', n); else, maxNumCompThreads(1); end
    if startsWith(setting, 'optical'), sizes = 3; matrices(pivlab); else, sizes = 1:2; end
    for i = sizes
        [label, name, count] = images{i, :};
        if quick, count = 4; end
        if n == 1, count = min(count, 12); end %#ok<FXSET>
        % windows of 16 px in 4 MP need more memory at this level than there is
        if startsWith(setting, 'extreme') && i == 2, continue, end
        windows = cases.(name).windows';
        times = [];
        % the first run does not count; one more if that takes more than a minute, else three
        while isempty(times) || numel(times) < 4 - 2 * (times(1) > 60)
            started = tic;
            if n > 1
                parfor k = 1:count, one(fullfile(bench, name), k, windows, setting); end
            else
                for k = 1:count, one(fullfile(bench, name), k, windows, setting); end
            end
            times(end + 1) = toc(started); %#ok<AGROW>
        end
        line = struct('program', 'PIVlab', 'setting', setting, 'images', label, 'threads', n, 'pairs', count, 'seconds', {num2cell(times(2:end))});
        out = fopen(fullfile(results, 'speed.jsonl'), 'a');
        fprintf(out, '%s\n', jsonencode(line));
        fclose(out);
        fprintf('PIVlab %s %s %d workers: %.1f ms per pair\n', setting, label, n, 1000 * median(times(2:end)) / count);
    end
    if n == 1, maxNumCompThreads('automatic'); end
end
end

function [x, y, u, v] = one(folder, k, windows, setting)
pair = cell(1, 2);
for n = 1:2
    pair{n} = imread(fullfile(folder, sprintf('B%05d_%s.tif', k, char('A' + n - 1))));
end
if ~isa(pair{1}, 'uint8')
    % it expects 256 grey levels
    top = double(max(max(pair{1}(:)), max(pair{2}(:))));
    pair = cellfun(@(p) uint8(255 * double(p) / top), pair, 'UniformOutput', false);
end
if startsWith(setting, 'optical')
    [x, y, u, v] = flow(pair, windows(end) / 2);
    return
end
pair = cellfun(@(p) preproc.PIVlab_preproc('in', p, 'clahe', 1, 'clahesize', 64), pair, 'UniformOutput', false);
passes = numel(windows);
windows(end + 1:4) = windows(end);
best = startsWith(setting, 'extreme');
warp = '*spline';
if startsWith(setting, 'standard'), warp = '*linear'; end
[x, y, u, v] = piv.piv_FFTmulti('image1', pair{1}, 'image2', pair{2}, 'interrogationarea', windows(1), 'step', windows(1) / 2, ...
    'subpixfinder', 1, 'passes', passes, 'int2', windows(2), 'int3', windows(3), 'int4', windows(4), 'imdeform', warp, ...
    'repeat', double(best), 'do_linear_correlation', double(~startsWith(setting, 'standard')));
[u, v] = postproc.PIVlab_postproc('u', u, 'v', v, 'valid_vel', [-50; 50; -50; 50], 'do_stdev_check', 1, 'stdthresh', 7, ...
    'do_local_median', 1, 'neigh_thresh', 3);
[u, v] = deal(misc.inpaint_nans(u, 4), misc.inpaint_nans(v, 4));
% its first pixel is number 1, and it gives the pixel right of the middle of a window
[x, y] = deal(x - 1.5, y - 1.5);
end

function [x, y, u, v] = flow(pair, step)
% Its default smoothness, called as its interface does, on images stretched as it does by default
smooth = 40;
pair = cellfun(@(p) imadjust(p, stretchlim(p), []), pair, 'UniformOutput', false);
[rows, columns] = size(pair{1});
[~, ~, u, v] = wOFV.RunMain(pair{1}, pair{2}, false(rows, columns), [1, 1, columns, rows], 10^(smooth * 0.1 - 5), ...
    ones(rows, columns), false, [3, 3], 3);
% a vector at every pixel; the mean of the four in the middle of every cell of `step` px, as for pivrust
middle = @(n) step / 2:step:n;
[i, j] = deal(middle(rows), middle(columns));
mean4 = @(c) (c(i, j) + c(i + 1, j) + c(i, j + 1) + c(i + 1, j + 1)) / 4;
[u, v] = deal(mean4(u), mean4(v));
[x, y] = meshgrid(j - 0.5, i - 0.5);
end

function matrices(pivlab)
% PIVlab downloads its wavelet matrices up to 2048 px (257 MB). Those that images of 256 px need are made here instead, by the same
% steps as in its own GenerateFilterMatrices.
folder = fullfile(pivlab, '+wOFV', 'Filter matrices', 'bior6.8');
[low, high] = wfilters('bior6.8', 'd');
[low, high] = deal(nonzeros(low), nonzeros(high));
for power = 4:8
    side = 2^power;
    file = fullfile(folder, num2str(side), 'Fmats.mat');
    if isfile(file), continue, end
    Fw = eye(side);
    for j = power:-1:1
        half = eye(2^j);
        smooth = wOFV.subsampling(half, 1) * wOFV.computeFsym(low, 2^j);
        rough = circshift(wOFV.subsampling(circshift(half, 1), 1) * wOFV.computeFsym(-high, 2^j), -1);
        Fw = blkdiag([smooth; rough], eye(side - 2^j)) * Fw;
    end
    Fw(2, :) = -Fw(2, :);
    FwInv = Fw \ eye(side);
    N = cell(1, 5);
    for order = 0:4, N{order + 1} = wOFV.computeNsym('bior6.8', order, side, 0); end
    [N0, N1, N2, N3, N4] = N{:};
    mkdir(fileparts(file));
    save(file, 'Fw', 'FwInv', 'N0', 'N1', 'N2', 'N3', 'N4');
end
end

function write(name, x, y, u, v)
save(name, 'x', 'y', 'u', 'v', '-v7');
end
