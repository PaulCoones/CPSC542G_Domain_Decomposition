function results = Lap2DTDriverICHOL(quickTest)
% IC-PCG-only companion to Lap2DTDriver.m (Experiment I).
% AI acknowledgement: created in part with ChatGPT.
% Run Lap2DTDriverICHOL or Lap2DTDriverICHOL(true) for a smoke test.
if nargin < 1, quickTest = false; end

%% Settings (edit here)
nList = [16 32 64 128 256 340 512 684 768 1024 1152];
workers = 2;
nRepeats = 4;                 % matches final_mesh_log(1).txt
cfg = struct('geometry','T-shape','runName','final_mesh_ICHOL', ...
    'drop',7e-5,'cgTol',1e-8,'maxIter',3000,'c',0,'peak',1,'width',1, ...
    'x1',4,'y1',2,'x2',2,'y2',2,'a',1,'nRepeats',nRepeats, ...
    'makePlots',true,'nPlot',NaN,'plotK',2);
% Start a matching thread pool when available (outside all timings).
% Set false to reproduce the earlier IC-only, no-pool protocol.
cfg.useParallel = true;
% A direct reference is required for err_pcg and direct-solve statistics.
% Set false only if you accept NaN direct/error columns.
cfg.computeReference = true;
if quickTest
    nList = [16 32];
    cfg.nRepeats = 1;
end
% One measured solve per repetition for each n, since IC-PCG does not use
% overlap. The summary repeats that baseline for study=1 and study=2.
cases = [nList(:),2*ones(numel(nList),1),workers*ones(numel(nList),1)];
results = runICHOLComparison(cfg,cases);
end
