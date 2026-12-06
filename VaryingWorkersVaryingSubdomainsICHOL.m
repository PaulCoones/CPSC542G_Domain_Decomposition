function results = VaryingWorkersVaryingSubdomainsICHOL(quickTest,fullGrid)
% IC-PCG-only companion to VaryingWorkersVaryingSubdomains.m.
% AI acknowledgement: created in part with ChatGPT.
% Default: exact cases used in presentation Experiments IV and V.
% VaryingWorkersVaryingSubdomainsICHOL(true) : smoke test.
% VaryingWorkersVaryingSubdomainsICHOL(false,true) : full original grid.
if nargin < 1, quickTest = false; end
if nargin < 2, fullGrid = false; end

%% Settings (edit here)
nList = [8 16 32 64 128];      % full original mesh list
qList = [1 2 3 4 6];         % K = q^2, full original partition list
workerList = [1 2 4 5 8 16 24];
nPlot = 128;
qPlot = 6;                   % K=36 for the strong-scaling plot
qSubdomainPlot = [2 3 4 6];  % K=[4 9 16 36] for Experiment IV
baseWorkers = 2;
nRepeats = 5;                % matches find_optimal_num_subdomains_log(1).txt
cfg = struct('geometry','Rectangle','runName','find_optimal_num_subdomains_ICHOL', ...
    'W',12,'H',12,'drop',7e-5,'cgTol',1e-8,'maxIter',3000, ...
    'c',0,'peak',1,'width',1,'nRepeats',nRepeats,'makePlots',true, ...
    'nPlot',nPlot,'plotK',qPlot^2,'baseWorkers',baseWorkers);
% Start a matching thread pool when available (outside all timings).
% Set false to reproduce the earlier IC-only, no-pool protocol.
cfg.useParallel = true;
% A direct reference is required for err_pcg and direct-solve statistics.
% Set false only if you accept NaN direct/error columns.
cfg.computeReference = true;
if quickTest
    nList = 8; qList = [2 6]; workerList = [1 2];
    nPlot = 8; qSubdomainPlot = [2 6]; cfg.nPlot = nPlot;
    cfg.nRepeats = 1;
end
if fullGrid
    [n,q,p] = ndgrid(nList,qList,workerList);
    cases = [n(:),q(:).^2,p(:)];
else
    % Union of the two plot selections; K=36,p=2 occurs only once.
    cases = [repmat(nPlot,numel(qSubdomainPlot),1),qSubdomainPlot(:).^2, ...
                 repmat(baseWorkers,numel(qSubdomainPlot),1); ...
             repmat(nPlot,numel(workerList),1),repmat(qPlot^2,numel(workerList),1),workerList(:)];
end
cases = unique(cases,'rows');
results = runICHOLComparison(cfg,cases);
end
