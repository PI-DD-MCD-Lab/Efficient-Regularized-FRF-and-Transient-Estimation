function comparison = compare_fixed_hyperparameters()
%COMPARE_FIXED_HYPERPARAMETERS Compare dense and HODLR EB calculations.
% This small example avoids the expensive hyperparameter grid search.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root); setup;
rng(1);
omg = linspace(0.2, 0.4, 64)';
U = randn(64,1) + 1i*randn(64,1);
Y = randn(64,1) + 1i*randn(64,1);
Ut = [U;conj(U)]; Yt = [Y;conj(Y)];
hp = log([1, 0.2, 0.4, 0.3, 0.1]);
tic;
[dense_cost, ~, dense_cf] = hyperest_eb(Ut,Yt,omg,hp,'DT','Interested');
comparison.dense_seconds = toc;
tic;
[hodlr_cost, ~, hodlr_cf, failed] = hyperest_hodlr_eb( ...
    Ut,Yt,omg,hp,16,1e-12,'DT','Interested');
comparison.hodlr_seconds = toc;
assert(~failed, 'HODLR factorization failed.');
comparison.relative_cost_error = abs(hodlr_cost-dense_cost)/max(1,abs(dense_cost));
comparison.relative_solution_error = norm(hodlr_cf-dense_cf)/max(1,norm(dense_cf));
assert(comparison.relative_cost_error < 1e-7, 'Cost comparison failed.');
assert(comparison.relative_solution_error < 1e-7, 'Solution comparison failed.');
disp(comparison);
end
