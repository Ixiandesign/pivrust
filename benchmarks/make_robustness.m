function make_robustness(data)
% Images with more and more noise, made by the script that Thielicke and Sonntag (2021) published with their paper.
%
%   matlab -batch "make_robustness('../data')"
%
% DATA/pivlab/Correlation_robustness_test.zip must be unpacked to DATA/pivlab/rob. Only the number of pairs (25 of the 500 per
% quality), the seed and the folder are changed.
text = fileread(fullfile(data, 'pivlab', 'rob', 'generate_images_slider_test.m'));
folder = fullfile(data, 'robustness');
if ~isfolder(folder), mkdir(folder); end
changes = {'clear all; clc;drawnow', ''; 'for iiii = 0:499', 'for iiii = 0:20:480'; ...
    'sum(100*clock)', '1000*badass+iiii'; '''c:\users\trash\desktop\slider_test\''', ['''' strrep(folder, '\', '/') '/''']};
for k = 1:size(changes, 1)
    assert(contains(text, changes{k, 1}), changes{k, 1});
    text = strrep(text, changes{k, 1}, changes{k, 2});
end
% the script draws three sets of numbers from the same clock; three different seeds keep them independent
parts = strsplit(text, '1000*badass+iiii');
assert(numel(parts) == 4);
text = [parts{1} '1000*badass+iiii' parts{2} '1000*badass+iiii+100000' parts{3} '1000*badass+iiii+200000' parts{4}];
randn('state', 1); rand('state', 1); %#ok<RAND>
eval(text);
end
