function pivlab_fields(pivlab, data, results, parts)
% Analyse the images of the validation with PIVlab and write the fields for pivrust-validation.
%
%   matlab -batch "pivlab_fields('PIVLAB', 'DATA', 'RESULTS')"
%
% PIVLAB is a copy of https://github.com/Shrediquette/PIVlab (made with 3.14), DATA the folder that pivrust-validation
% downloads to and draws images in (run it once before). The settings are those of PIVlab's correlation robustness
% "extreme" unless stated.
% PARTS chooses from 'images', 'robustness' and 'ensemble'; without it, everything runs.
if nargin < 4, parts = {'images', 'robustness', 'ensemble'}; end
addpath(pivlab);
if ~isfolder(results), mkdir(results); end
if any(strcmp(parts, 'images')), images(data, results); end
if any(strcmp(parts, 'robustness')), robustness(fullfile(data, 'made', 'robustness'), results); end
if any(strcmp(parts, 'ensemble')), ensemble(fullfile(data, 'made', 'ensemble'), results); end
end

function images(data, results)
usual = [64 32 32];
disc = fullfile(data, 'challenge', '4th_PIV-Challenge_Case_F');
analyse('case_f', fullfile(disc, 'F_00001.tif'), fullfile(disc, 'F_00002.tif'), usual, results, []);
waves = fullfile(data, 'challenge', 'A4');
analyse('a4', fullfile(waves, 'A4001_a.tif'), fullfile(waves, 'A4001_b.tif'), [64 32 16], results, [901 1 1099 1599]);
for k = 1:8
    windows = [64 32 24];
    if k == 2, windows = [128 64 32 24]; end
    pair = arrayfun(@(n) fullfile(data, 'vsj', sprintf('piv%02d_%d.bmp', k, n)), 1:2, 'UniformOutput', false);
    analyse(sprintf('vsj_%02d', k), pair{:}, windows, results, []);
end
series = {'F001', 'MS_images_F001'; 'F005', 'MS_Images_F005'};
for s = 1:2
    folder = fullfile(data, 'jet', 'Unsteady_Inviscid_core', series{s, 2});
    for k = 10:59
        pair = arrayfun(@(n) fullfile(folder, sprintf('B%05d.tif', n)), [k k + 1], 'UniformOutput', false);
        analyse(sprintf('jet_%s_%05d', series{s, 1}, k), pair{:}, usual, results, []);
    end
end
end

function robustness(images, results)
% bias, scatter and share of vectors off by more than 1 px along y, without the outermost vectors
% what +piv/CorrQuality.m switches on for each level; a vector that PIVlab leaves empty is a wrong one
levels = {'standard', 0, 0, '*linear'; 'high', 1, 0, '*spline'; 'extreme', 1, 1, '*spline'};
for l = 1:3
    out = fopen(fullfile(results, ['robustness_' levels{l, 1} '.csv']), 'w');
    fprintf(out, 'quality,pair,bias,scatter,wrong\n');
    for quality = 0:5
        for k = 0:24
            pair = cell(1, 2);
            for n = 1:2
                name = sprintf('%d_%02d_%s.png', quality, k, char('a' + n - 1));
                pair{n} = preproc.PIVlab_preproc('in', imread(fullfile(images, name)), 'clahe', 1, 'clahesize', 20);
            end
            [~, ~, ~, v] = piv.piv_FFTmulti('image1', pair{1}, 'image2', pair{2}, 'interrogationarea', 64, 'step', 32, ...
                'subpixfinder', 1, 'passes', 3, 'int2', 32, 'int3', 24, 'int4', 24, 'imdeform', levels{l, 4}, ...
                'do_linear_correlation', levels{l, 2}, 'repeat', levels{l, 3});
            off = double(v(2:end - 1, 2:end - 1)) - 3.7924 * k / 24;
            off = off(:);
            fprintf(out, '%d,%d,%.6f,%.6f,%.6f\n', quality, k, abs(mean(off, 'omitnan')), std(off, 1, 'omitnan'), mean(~(abs(off) <= 1)));
        end
        fprintf('robustness %s, quality %d\n', levels{l, 1}, quality);
    end
    fclose(out);
end
end

function ensemble(images, results)
names = cell(150, 1);
for k = 0:74
    names{2 * k + 1} = fullfile(images, sprintf('%02d_a.png', k));
    names{2 * k + 2} = fullfile(images, sprintf('%02d_b.png', k));
end
[x, y, u, v] = piv.piv_FFTensemble('filepath', names, 'interrogationarea', 64, 'step', 32, 'passes', 2, 'int2', 64, 'clahe', 0);
save_field(fullfile(results, 'ensemble_together.csv'), x, y, u, v);
[us, vs] = deal(0);
for k = 1:75
    [x, y, u, v] = piv.piv_FFTmulti('image1', imread(names{2 * k - 1}), 'image2', imread(names{2 * k}), ...
        'interrogationarea', 64, 'step', 32, 'subpixfinder', 1, 'passes', 2, 'int2', 64);
    [us, vs] = deal(us + double(u) / 75, vs + double(v) / 75);
end
save_field(fullfile(results, 'ensemble_single.csv'), x, y, us, vs);
end

function analyse(name, first, second, windows, results, roi)
[a, b] = deal(double(imread(first)), double(imread(second)));
% PIVlab expects 8 bits per pixel
top = max(a(:));
[a, b] = deal(uint8(255 * a / top), uint8(255 * b / top));
passes = numel(windows);
windows(end + 1:4) = windows(end);
[x, y, u, v] = piv.piv_FFTmulti('image1', a, 'image2', b, 'interrogationarea', windows(1), 'step', windows(1) / 2, ...
    'subpixfinder', 1, 'roi_inpt', roi, 'passes', passes, 'int2', windows(2), 'int3', windows(3), 'int4', windows(4), ...
    'imdeform', '*spline', 'repeat', 1, 'do_linear_correlation', 1);
save_field(fullfile(results, [name '.csv']), x, y, u, v);
fprintf('%s %d x %d, %.3f\n', name, size(u, 2), size(u, 1), mean(~isnan(u(:))));
end

function save_field(name, x, y, u, v)
% its first pixel is number 1
[x, y] = deal(double(x) - 1, double(y) - 1);
out = fopen(name, 'w');
fprintf(out, '# pivrust vector field; length=px; velocity=px/pair\nx,y,u,v\n');
values = [reshape(x', 1, []); reshape(y', 1, []); reshape(double(u)', 1, []); reshape(double(v)', 1, [])];
for p = values
    if any(isnan(p))
        fprintf(out, '%.1f,%.1f,,\n', p(1), p(2));
    else
        fprintf(out, '%.1f,%.1f,%.4f,%.4f\n', p);
    end
end
fclose(out);
end
