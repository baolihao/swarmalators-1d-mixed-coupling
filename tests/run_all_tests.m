function run_all_tests()
%RUN_ALL_TESTS Run every test in this folder.
%
%   Usage:  startup_paths; addpath tests; run_all_tests
%
%   Total runtime is roughly one minute, dominated by
%   TEST_THEORY_VS_NUMERICS.

tests = {@test_rhs_equivalence, @test_polarized_fixed_point, @test_sync_spectrum, ...
         @test_theory_vs_numerics, @test_unsteady_states};

nFail = 0;
for i = 1:numel(tests)
    name = func2str(tests{i});
    fprintf('\n=== %s ===\n', name);
    try
        tests{i}();
    catch err
        nFail = nFail + 1;
        fprintf('FAILED: %s\n', err.message);
    end
end

fprintf('\n%d/%d test files passed.\n', numel(tests) - nFail, numel(tests));
if nFail > 0
    error('run_all_tests:failure', '%d test file(s) failed.', nFail);
end
end
