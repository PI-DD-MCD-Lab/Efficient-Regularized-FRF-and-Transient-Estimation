function EstInfo = run_estimation(experiment, repetition, method, criterion)
%RUN_ESTIMATION Estimate an FRF and transient from a supplied dataset.
% Example: EstInfo = run_estimation('Simu1', 1, 'HODLR', 'GML');
% Grid initialization and optimization can take substantial time.
if nargin < 1, experiment = 'Simu1'; end
if nargin < 2, repetition = 1; end
if nargin < 3, method = 'HODLR'; end
if nargin < 4, criterion = 'GML'; end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root); setup;
assert(any(strcmp(experiment, {'Simu1','Simu2'})), 'Use Simu1 or Simu2.');
loaded = load(fullfile(root, 'Databank', experiment, ...
    sprintf('data_repi=%d.mat', repetition)), 'DATA');
DATA = loaded.DATA;
hpinfo = {criterion, DATA.noise_variance_freq};
tic;
switch upper(method)
    case 'HODLR'
        EstInfo = rfrf_hodlr(DATA, 1e-13, 128, hpinfo, 'DT');
    case 'REG'
        EstInfo = rfrf_reg(DATA, hpinfo, 'DT');
    otherwise
        error('Supported methods are HODLR and REG.');
end
EstInfo.elapsed_seconds = toc;
% Return estimates without overwriting historical data or results.
end
