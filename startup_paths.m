function startup_paths()
%STARTUP_PATHS Add this repository's folders to the MATLAB path.
%
%   Run this once per session before using anything else:
%
%       >> startup_paths
%
%   Adds src/, theory/, plotting/ and figures/ (relative to this file, so it
%   works regardless of the current working directory).

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src'));
addpath(fullfile(here, 'theory'));
addpath(fullfile(here, 'plotting'));
addpath(fullfile(here, 'figures'));

if ~exist(fullfile(here, 'results'), 'dir')
    mkdir(fullfile(here, 'results'));
end

fprintf('1D swarmalator model: paths added (src, theory, plotting, figures).\n');
end
