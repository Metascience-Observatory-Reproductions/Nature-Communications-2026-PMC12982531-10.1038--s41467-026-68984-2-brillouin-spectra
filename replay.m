% Regenerate the three Figure 1B baseline blocks (MATLAB default stream, seed 5489).
% Runs in MATLAB and GNU Octave. In Octave the state is loaded from the file next to this script.
if exist('OCTAVE_VERSION', 'builtin')
  rand('state', load('mt19937_seed5489_state.txt'));
else
  rng('default');
end
t = dlmread('PMC12982531-brillouin-spectra.csv', ',', 1, 0);   % sheet_row, A(freq), B, C, D, ...
row = t(:, 1);
x = 1 + 59 * rand(65, 1);          % raw baseline, sheet rows 39-103
c = 70 + 230 * rand(47, 1);        % column C, sheet rows 50-96
d = 310 + 730 * rand(49, 1);       % column D, sheet rows 56-104
b = (x(1:63) + x(2:64) + x(3:65)) / 3;   % column B, sheet rows 41-103 (trailing 3-point mean)
tol = 1e-9;
pubB = t(row >= 41 & row <= 103, 3);
pubC = t(row >= 50 & row <= 96, 4);
pubD = t(row >= 56 & row <= 104, 5);
okB = abs(pubB - b) < tol;
okC = abs(pubC - c) < tol;
okD = abs(pubD - d) < tol;
fprintf('column B (sheet rows 41-103): %d of %d cells reproduced\n', nnz(okB), numel(okB));
fprintf('column C (sheet rows 50-96): %d of %d cells reproduced\n', nnz(okC), numel(okC));
fprintf('column D (sheet rows 56-104): %d of %d cells reproduced\n', nnz(okD), numel(okD));
fprintf('\n%d of %d cells reproduced in MATLAB/Octave.\n', nnz(okB) + nnz(okC) + nnz(okD), numel(okB) + numel(okC) + numel(okD));
