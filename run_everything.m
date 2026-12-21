function run_everything(mode)
%RUN_EVERYTHING Smoke-test the whole repository in one call.
%
%   run_everything          % 'quick' -- a few minutes, coarse sweeps
%   run_everything('full')  % paper-resolution sweeps, much slower
%
%   Runs the tests, then every figure script, catching errors so that one
%   failure does not stop the rest.  Prints a summary table at the end and
%   leaves the PNGs in results/.
%
%   'quick' mode coarsens the parameter sweeps (fewer p values, smaller N) so
%   that you find out whether the CODE runs before committing to hours of CPU.
%   Figs. 3, 4, 6 and 7 will look ragged in quick mode -- that is expected.
%
%   NOTE ON T
%   Quick mode keeps T = 800 rather than dropping it further.  That is close to
%   the shortest run in which the transients have decayed; below it the
%   residual drift is large enough that CLASSIFY_STATE reads settling states as
%   unsteady, and the fig04 phase diagram comes out speckled.  Coarsen the
%   GRID to save time, not the integration time.
%
%   Expected quick-mode runtime: roughly 10-20 minutes depending on machine.
%   Expected full-mode runtime:  hours, dominated by fig04.

if nargin < 1, mode = 'quick'; end
quick = strcmpi(mode, 'quick');

here = fileparts(mfilename('fullpath'));
run(fullfile(here, 'startup_paths.m'));
addpath(fullfile(here, 'tests'));

jobs = {};
jobs{end+1} = {'tests',  @() run_all_tests()};
jobs{end+1} = {'fig01',  @() fig01_stationary_states()};
jobs{end+1} = {'fig02',  @() fig02_x_theta_plane()};
jobs{end+1} = {'fig05',  @() fig05_unsteady_states()};

if quick
    jobs{end+1} = {'fig03', @() fig03_order_parameters_vs_p( ...
        struct('pvals', 0:0.1:1, 'N', 300, 'T', 800, 'dt', 2))};
    jobs{end+1} = {'fig04', @() fig04_phase_diagram( ...
        struct('pvals', 0.05:0.1:0.95, 'Knvals', -4.75:0.5:-0.25, ...
               'N', 300, 'T', 800, 'dt', 4))};
    jobs{end+1} = {'fig06', @() fig06_rotation_fractions( ...
        struct('pvals', 0.1:0.1:1, 'N', 300, 'T', 800, 'dt', 2))};
    jobs{end+1} = {'fig07', @() fig07_gaussian_couplings( ...
        struct('muvals', -3:0.5:1, 'pvals', 0:0.1:1, ...
               'N', 300, 'T', 800, 'dt', 2))};
else
    jobs{end+1} = {'fig03', @() fig03_order_parameters_vs_p()};
    jobs{end+1} = {'fig04', @() fig04_phase_diagram(struct('N', 5000))};
    jobs{end+1} = {'fig06', @() fig06_rotation_fractions()};
    jobs{end+1} = {'fig07', @() fig07_gaussian_couplings()};
end

names   = cell(1, numel(jobs));
status  = cell(1, numel(jobs));
seconds = zeros(1, numel(jobs));

for i = 1:numel(jobs)
    names{i} = jobs{i}{1};
    fprintf('\n========== %s ==========\n', names{i});
    t0 = tic;
    try
        jobs{i}{2}();
        status{i} = 'OK';
    catch err
        status{i} = 'FAIL';
        fprintf(2, 'ERROR in %s: %s\n', names{i}, err.message);
        if ~isempty(err.stack)
            fprintf(2, '   at %s line %d\n', err.stack(1).name, err.stack(1).line);
        end
    end
    seconds(i) = toc(t0);
end

fprintf('\n================ SUMMARY (%s mode) ================\n', mode);
for i = 1:numel(jobs)
    fprintf('  %-8s %-5s %7.1f s\n', names{i}, status{i}, seconds(i));
end
nFail = sum(strcmp(status, 'FAIL'));
fprintf('  %d of %d succeeded.  PNGs are in results/\n', ...
        numel(jobs) - nFail, numel(jobs));
if nFail > 0
    fprintf(2, '\n  Paste the ERROR lines above back to fix them.\n');
end
end
