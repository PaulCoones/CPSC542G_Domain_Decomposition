%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%    AI ACKNOWLEDGEMENT     %%%
%%%    ------------------     %%%
%%%  CREATED IN PART THROUGH  %%%
%%%    THE COMBINED USE OF    %%%
%%%    CLAUDE AND CHATGPT     %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Lap2DTOmegaDriver.m
% Test the effect of the relaxation parameter omega on additive Schwarz
% on the fixed T-shaped domain of Lap2DTDriver (study 1). The mesh, source,
% Dirichlet BCs, overlap and zero initial guess are the same for every run.
% A and b, including the overlapping subdomains, are built only once.
% A\b is computed in one timing batch (fastest of nRepeats) and is the reference
% for every error. The additive Schwarz timings include local setup.
% For two overlapping subdomains, the sum of the two A-orthogonal
% projections has largest eigenvalue 2. Thus 0 < omega < 1 guarantees
% convergence in exact arithmetic; omega <= 0 never converges (omega = 0
% never changes u), omega = 1 is marginal, and omega > 1 admits divergent
% modes. Test a few such cases with a separate sweep cap.
% The cap is recorded for each omega; do not treat reaching it as proof
% of mathematical divergence. The actual true residual determines status.
% Everything is saved progressively, with the same CSV/figure helpers,
% timing conventions and Linux peak-memory helpers as the geometry and
% mesh drivers. Each completed omega is copied to MATLAB Drive.
% Figures stay hidden, and only converged solutions are visualized.
% Save a full omega summary and a stable-range summary (0 < omega < 1) so
% divergent residuals do not obscure the differences between converged runs.
% No solver or visualizer is changed by this driver.
%
% The theoretical optimum omega (testOmegaOpt) is computed and run as one
% more omega value. Additive Schwarz is the Richardson iteration
% u <- u + omega*B*(b - A*u), with B = sum_k R_k'*inv(A(Jk,Jk))*R_k, so each
% sweep multiplies the error by I - omega*P, where P = B*A = P_1 + P_2. P has
% real eigenvalues in [lambdaMin, lambdaMax] (lambdaMax = 2 when the
% subdomains overlap), and the spectral radius max|1 - omega*lambda| is
% smallest at omega_opt = 2/(lambdaMin + lambdaMax), where it equals
% (lambdaMax - lambdaMin)/(lambdaMax + lambdaMin). Once A is built, eigs
% finds lambdaMin and lambdaMax (Krylov iterations, each one product with
% P, about the cost of one sweep), and omega_opt gets its own row in the
% CSV (isOmegaOpt = 1, with lambdaMin, lambdaMax and omegaOpt in every row),
% a ring and a dotted line in the summary plots, and a solution plot like
% the other omega values.
%
% Requires: Lap2DTshape.m, addSchwarz.m, GaussSource.m,
%           visualizeMySolution.m (if visualize is true).

clear; clc;

%% Settings
runName = 'final_omega_test';
addTimestamp = true;

domainName = 'T-shape';
x1 = 4;
y1 = 2;
x2 = 2;
y2 = 2;
a = 1;

n = 512;                  % fixed grid, h = 1/n
overlap = 0.25;           % study 1 of Lap2DTDriver: m = overlap*n
omegaList = [0.01, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.725, 0.75, ...
    0.775, 0.78, 0.79, 0.7925, 0.795, 0.7975, 0.8, 0.8025, 0.805, 0.8075, ...
    0.81, 0.9, 0.99, 1.0, 1.01, 1.1];
testOmegaOpt = true;      % also compute the theoretical optimum omega and run it as one more case
peak = 1;
width = 1;
c = 0;
cgTol = 1e-8;
maxIter = 3000;           % same cap as Lap2DTDriver, for 0 < omega < 1
maxIterUnstable = 1000;   % cap for omega <= 0 and omega >= 1, to limit time on these cases
nRepeats = 1;             % fastest repetition and matching outputs
useParallel = true;
nThreads = 2;
quickTest = false;        % small grid and four omega values, including unstable ones

saveCSV = true;
makePlots = true;
memBudgetGB = 29;
visualize = true;
visualizeOmega = [];     % [] = all converged omega values; otherwise a subset
plotFormats = {'png','fig'};
localRoot = '';
resultsRoot = '';

if quickTest
    n = 16;
    omegaList = [0.5 0.95 1 1.05];
    nRepeats = 1;
    maxIterUnstable = 100;
end
validateattributes(n,{'numeric'},{'scalar','integer','positive'});
validateattributes(omegaList,{'numeric'},{'vector','nonempty','real','finite'});
validateattributes(nRepeats,{'numeric'},{'scalar','integer','positive'});
validateattributes(maxIter,{'numeric'},{'scalar','integer','positive'});
validateattributes(maxIterUnstable,{'numeric'},{'scalar','integer','positive'});
validateattributes(nThreads,{'numeric'},{'scalar','integer','positive'});
validateattributes(cgTol,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(overlap,{'numeric'},{'scalar','real','finite','nonnegative'});
omegaList = unique(omegaList(:),'sorted');
if testOmegaOpt
    omegaList(end+1) = NaN;   % the theoretical optimum, filled in once A is built
end
h = 1/n;
m = overlap*n;
assert(abs(m-round(m)) <= 1e-9,'overlap*n must be an integer.');
m = round(m);
sourceFcn = GaussSource(x1/2,y1,peak,width);

%% Output folders: one per run, written locally and copied to MATLAB Drive
% Every file is written to the local folder first, so the results are kept
% even if MATLAB Drive is unavailable; after every omega the new and changed
% files are copied to the MATLAB Drive folder.
if isempty(localRoot)
    localRoot = fullfile(pwd,'DD results');
end
if isempty(resultsRoot)
    try
        resultsRoot = fullfile(matlabdrive,'DD results');   % needs MATLAB Connector running
    catch
        warning(['MATLAB Drive not found (install and start MATLAB Connector); ' ...
                 'keeping only the local copy.']);
    end
end
assert(~isempty(runName) && ~any(ismember(runName,'/\:*?"<>|')), ...
       'runName must be a valid file name (no / \ : * ? " < > |).');
runFolder = runName;
if addTimestamp
    runFolder = [runName '_' char(datetime('now','Format','yyyy-MM-dd_HHmm'))];
end
runDir = fullfile(localRoot,runFolder);     % every file is written here
driveDir = '';                              % and copied here
if ~isempty(resultsRoot) && ~strcmp(fullfile(resultsRoot),fullfile(localRoot))
    driveDir = fullfile(resultsRoot,runFolder);
end
if ~isfolder(runDir)
    mkdir(runDir);
end
if ~isempty(driveDir) && ~isfolder(driveDir)
    [ok,msg] = mkdir(driveDir);
    if ~ok
        warning('Could not create %s (%s); keeping only the local copy.',driveDir,msg);
        driveDir = '';
    end
end
csvFile = fullfile(runDir,[runName '.csv']);
plotDir = fullfile(runDir,[runName '_plots']);
logFile = fullfile(runDir,[runName '_log.txt']);
statsFile = fullfile(runDir,[runName '_solution_stats.txt']);
if (makePlots || visualize) && ~isfolder(plotDir)
    mkdir(plotDir);
end

diary off
diary(logFile);                % record everything printed, including the tables
fprintf('Results for this run go to %s\n',runDir);
if ~isempty(driveDir)
    fprintf('and are copied after every omega to %s\n',driveDir);
end
tAll = tic;

%% Parallel pool and compatibility checks
% A thread pool with exactly nThreads workers, as in Lap2DTDriver. Any other
% pool that is already open (process-based, or a different size) is shut
% down and replaced.
nWorkers = 0;
if useParallel && ~isempty(ver('parallel'))
    try
        pool = gcp('nocreate');
        if ~isempty(pool) && ~(isa(pool,'parallel.ThreadPool') && pool.NumWorkers == nThreads)
            delete(pool);                          % wrong kind of pool, or wrong size
            pool = [];
        end
        if isempty(pool)
            pool = parpool('Threads',nThreads);    % the size argument needs R2022b or later
        end
        nWorkers = pool.NumWorkers;
    catch err
        warning('Lap2DTOmegaDriver:noPool','Could not start a thread pool: %s',err.message);
    end
end
maxNumCompThreads('automatic');      % all cores, undoing any limit left from an earlier run
allCompThreads = maxNumCompThreads;  % for building the systems, A\b and the plots
fprintf(['Thread workers: %d (0 means no pool). Computational threads: %d for building the ' ...
         'system, A\\b and the plots; %d for additive Schwarz\n'], ...
        nWorkers,allCompThreads,nThreads);
assert(nargout('addSchwarz') >= 2 || nargout('addSchwarz') < 0, ...
    'addSchwarz must return [u,iter].');

%% Initialize the study
nCases = numel(omegaList);
domainCol = repmat({domainName},nCases,1);
colNames = csvColumns();
col = cell2struct(num2cell(1:numel(colNames)),colNames,2);
res = nan(nCases,numel(colNames));
res(:,[col.x1,col.y1,col.x2,col.y2,col.a,col.n,col.m,col.h,col.study]) = ...
    repmat([x1,y1,x2,y2,a,n,m,h,1],nCases,1);
res(:,col.omega) = omegaList;
res(:,col.isOmegaOpt) = isnan(omegaList);   % the row reserved for the theoretical optimum
res(:,col.maxSweeps) = maxIter;
res(omegaList <= 0 | omegaList >= 1,col.maxSweeps) = maxIterUnstable;
res(:,[col.tol,col.nRepeats,col.nThreads,col.nWorkers,col.c,col.peak,col.width]) = ...
    repmat([cgTol,nRepeats,nThreads,nWorkers,c,peak,width],nCases,1);
res(:,col.overlapAmplification) = abs(1-2*omegaList);
% Record planned cases immediately; NaN status means not yet run.
results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,nCases);
fprintf('\nFixed T-shape: n = %d, m = %d, N expected = %d, tolerance %.1e\n', ...
        n,m,(n*x1-1)*(n*y1-1)+(n*x2-1)*(n*y2-1)+n*x2-1,cgTol);
fprintf('omega values: %s\n',num2str(omegaList(isfinite(omegaList))'));
if testOmegaOpt
    fprintf('plus the theoretical optimum omega, computed once A is built\n');
end
fprintf(['Time includes setup; fastest of %d repetitions. Status: 1 converged, ' ...
         '0 not converged, -1 failed, NaN not run.\n'],nRepeats);
fprintf('Sweep caps: %d for 0 < omega < 1, %d otherwise.\n',maxIter,maxIterUnstable);

%% Warm-up (outside timing)
try
    [A0,b0,~,~,~,J10,J20] = Lap2DTshape(x1,y1,x2,y2,a,2,sourceFcn,c,1);
    x0 = A0\b0; %#ok<NASGU>
    maxNumCompThreads(nThreads);
    addSchwarz(A0,b0,{J10,J20},cgTol,maxIter,zeros(size(b0)),0.5);
catch err
    fprintf('Warm-up failed: %s\n',err.message);
end
maxNumCompThreads(allCompThreads);
clear A0 b0 x0 J10 J20

% Peak memory per step: the peak is reset before each step and read after it
memTracking = resetPeakMemory() && isfinite(peakMemoryGB());
if memTracking
    resetMem = @resetPeakMemory;
    memPeak  = @peakMemoryGB;
    fprintf('Peak memory is measured for every step; MATLAB uses %.1f GB after the warm-up\n', ...
            peakMemoryGB());
else
    resetMem = @() false;
    memPeak  = @() NaN;
    fprintf('Peak memory can''t be measured here (it needs Linux), so the mem_ columns stay empty\n');
end

%% Build the fixed system once
resetMem();
try
    tBuild = tic;
    [A,b,I1,I2,Gamma,J1,J2] = Lap2DTshape(x1,y1,x2,y2,a,n,sourceFcn,c,m);
    res(:,col.time_build) = toc(tBuild);
catch err
    res(:,col.mem_build) = memPeak();
    fprintf('Assembly failed: %s\n',err.message);
    results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,nCases);
    diary off
    copyToDrive(runDir,driveDir);
    return
end
res(:,col.mem_build) = memPeak();
N = size(A,1);
res(:,[col.N,col.NC]) = repmat([N,numel(Gamma)],nCases,1);
Jk = {J1,J2};
sharedNodes = intersect(J1,J2);
res(:,col.NShared) = numel(sharedNodes);
% For zero initial guess and exactly two subdomains, the overlap residual
% is multiplied by (1-2*omega) on each exact AS sweep. Record its initial
% magnitude to establish whether the unstable mode is excited.
sharedInitial = norm(b(sharedNodes),2);
res(:,col.overlapResidualInitial) = sharedInitial;
results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,nCases);
fprintf('Built once: N = %d, NC = %d, shared unknowns = %d, time %.3g s.\n', ...
    N,numel(Gamma),numel(sharedNodes),res(1,col.time_build));

%% Reference: direct solve of the whole system, on all cores
uRef = [];
resetMem();
try
    [out,tDirect] = timeRuns(@() A\b,1,nRepeats);
    uRef = out{1};
    clear out
    assert(isreal(uRef) && numel(uRef) == N && all(isfinite(uRef(:))), ...
           'Direct reference is invalid or nonfinite.');
    uRef = uRef(:);
    res(:,col.time_direct) = tDirect;
    refScale = norm(b,2);
    if refScale == 0, refScale = 1; end
    refRelres = norm(b-A*uRef,2)/refScale;
    res(:,col.relres_direct) = refRelres;
    if ~isfinite(refRelres) || refRelres > cgTol
        fprintf('Direct reference did not meet tolerance (relres %.3e). Errors are NaN.\n',refRelres);
        uRef = [];
    end
catch err
    uRef = [];
    fprintf('Direct reference unavailable: %s. Errors will be NaN.\n',err.message);
end
clear out
res(:,col.mem_direct) = memPeak();
results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,nCases);
copyToDrive(runDir,driveDir);

%% Theoretical optimum omega, on all cores
% The extreme eigenvalues of P = B*A for this A and these subdomains give
% omega_opt = 2/(lambdaMin + lambdaMax). It fills the row reserved for it,
% and the rows are put back in increasing omega. If eigs fails, that row
% keeps omega = NaN and is skipped.
if testOmegaOpt
    resetMem();
    try
        tEig = tic;
        [lambdaMin,lambdaMax,eigFlag] = schwarzSpectrum(A,Jk);
        res(:,col.time_eigs) = toc(tEig);
        omegaOpt = 2/(lambdaMin+lambdaMax);
        rhoOpt = (lambdaMax-lambdaMin)/(lambdaMax+lambdaMin);
        res(:,[col.lambdaMin,col.lambdaMax,col.omegaOpt]) = ...
            repmat([lambdaMin,lambdaMax,omegaOpt],nCases,1);
        opt = res(:,col.isOmegaOpt) == 1;
        res(opt,[col.omega,col.overlapAmplification]) = [omegaOpt,abs(1-2*omegaOpt)];
        [~,order] = sort(res(:,col.omega));
        res = res(order,:);
        omegaList = res(:,col.omega);
        fprintf(['\nTheoretical optimum: lambda_min(P) = %.6g, lambda_max(P) = %.6g, so ' ...
                 'omega_opt = 2/(lambda_min + lambda_max) = %.6g (eigs: %.3g s).\n' ...
                 'Predicted error reduction per sweep at omega_opt: %.4g, about %d sweeps ' ...
                 'to the tolerance.\n'], ...
                lambdaMin,lambdaMax,omegaOpt,res(1,col.time_eigs),rhoOpt, ...
                ceil(log(cgTol)/log(rhoOpt)));
        if eigFlag ~= 0
            fprintf('   eigs did not reach its tolerance, so omega_opt may be inexact.\n');
        end
    catch err
        fprintf('\nTheoretical optimum unavailable (%s); its row is skipped.\n',err.message);
    end
    res(:,col.mem_eigs) = memPeak();
    results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,nCases);
end

%% Numerical experiments: one omega at a time
for t = 1:nCases
    omega = omegaList(t);
    isOpt = res(t,col.isOmegaOpt) == 1;
    maxSweeps = res(t,col.maxSweeps);
    if isnan(omega)
        fprintf('\nCase %d of %d: the theoretical optimum omega is unavailable; skipped.\n', ...
            t,nCases);
        continue
    end
    optTag = '';
    if isOpt
        optTag = ' (theoretical optimum)';
    end
    fprintf('\n%s\nCase %d of %d: omega = %.4g%s, maxSweeps = %d\n%s\n', ...
        repmat('=',1,80),t,nCases,omega,optTag,maxSweeps,repmat('=',1,80));
    u = [];
    status = -1;
    maxNumCompThreads(nThreads);
    resetMem();
    try
        [out,tRun] = timeRuns(@() addSchwarz(A,b,Jk,cgTol,maxSweeps,zeros(size(b)),omega),2,nRepeats);
        [u,iter] = out{:};
        clear out
        % Keep the timing and iteration count even if the solution diverged.
        res(t,[col.time_addSchwarz,col.iters_addSchwarz]) = [tRun,iter];
        [relErr,relres,status] = assessSolution(u,uRef,A,b,cgTol,0);
        res(t,[col.err_addSchwarz,col.relres_addSchwarz,col.status_addSchwarz]) = ...
            [relErr,relres,status];
        if status ~= -1 && sharedInitial > 0
            rTrue = b-A*u;
            res(t,col.overlapResidualRatio) = norm(rTrue(sharedNodes),2)/sharedInitial;
            clear rTrue
        end
        if status ~= 1
            fprintf('AS did not pass convergence checks: relative residual %.3e, sweeps %d.\n', ...
                relres,iter);
        end
    catch err
        status = -1;
        res(t,col.status_addSchwarz) = -1;
        fprintf('Additive Schwarz failed: %s\n',err.message);
    end
    res(t,col.mem_addSchwarz) = memPeak();
    maxNumCompThreads(allCompThreads);
    clear out

    % Save the entire results table (including planned rows) before plotting.
    results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,nCases);
    printResults(results,t,nCases);
    copyToDrive(runDir,driveDir);

    if makePlots
        try
            saveSummary(results,n,m,cgTol,memBudgetGB,plotDir,plotFormats,'summary_omega');
            stableRows = results(results.omega > 0 & results.omega < 1,:);
            if ~isempty(stableRows)
                saveSummary(stableRows,n,m,cgTol,memBudgetGB,plotDir,plotFormats, ...
                    'summary_omega_stable_range');
            end
        catch err
            fprintf('Summary plotting failed: %s\n',err.message);
        end
    end

    % No solution surface is meaningful for divergent or unconverged runs.
    if visualize && status == 1 && (isempty(visualizeOmega) || isOpt || ...
            any(abs(visualizeOmega-omega) <= 8*eps(max(1,omega))))
        if isempty(uRef)
            fprintf('Solution plot skipped: no verified direct reference.\n');
        else
            reference = struct('uDirect',uRef,'directSolveTime',res(t,col.time_direct));
            if isOpt
                label = sprintf('Additive Schwarz, theoretical optimum omega = %.6g',omega);
                fileName = sprintf('n%04d_m%d_omega_opt',n,m);
            else
                label = sprintf('Additive Schwarz, omega = %.6g',omega);
                fileName = sprintf('n%04d_m%d_omega_%s',n,m,strrep(sprintf('%.15g',omega),'.','p'));
            end
            plotSolution(u,A,b,I1,I2,Gamma,J1,J2,x1,y1,x2,y2,a,n,m,c,sourceFcn, ...
                reference,label,domainName,plotDir,fileName,plotFormats,statsFile);
            clear reference
        end
    end
    clear u iter relErr relres rTrue
    fprintf('Omega %.6g checkpoint complete.\n',omega);
    copyToDrive(runDir,driveDir);
end

%% Final results
results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,nCases);
printResults(results,nCases,nCases);
good = find(results.status_addSchwarz == 1);
if ~isempty(good)
    [~,q] = min(results.time_addSchwarz(good));
    fastest = good(q);
    [~,q] = min(results.iters_addSchwarz(good));
    fewest = good(q);
    fprintf('\nFastest converged omega = %.6g (%.4g s).\n', ...
        results.omega(fastest),results.time_addSchwarz(fastest));
    fprintf('Fewest sweeps: omega = %.6g (%d sweeps).\n', ...
        results.omega(fewest),results.iters_addSchwarz(fewest));
else
    fprintf('\nNo omega met the convergence tolerance.\n');
end
opt = find(results.isOmegaOpt == 1 & isfinite(results.omega));
if ~isempty(opt)
    fprintf(['Theoretical optimum omega = %.6g (lambda_min %.4g, lambda_max %.4g): ' ...
             '%g sweeps, %.4g s, status %g.\n'], ...
        results.omega(opt),results.lambdaMin(opt),results.lambdaMax(opt), ...
        results.iters_addSchwarz(opt),results.time_addSchwarz(opt),results.status_addSchwarz(opt));
end
fprintf('\nTotal time: %.2f h. All results for this run are in %s\n',toc(tAll)/3600,runDir);
if ~isempty(driveDir), fprintf('and in %s\n',driveDir); end
clear A b I1 I2 Gamma J1 J2 Jk sharedNodes uRef
diary off
copyToDrive(runDir,driveDir);

%% Local functions of this driver
function names = csvColumns()
% Retain the geometry and mesh CSV's column names for shared quantities.
% Only additive Schwarz is run; omega and its sweep cap are additional
% columns. Build/direct quantities refer to the same single fixed system
% and are repeated per row for convenience (do not sum them). The last six
% columns are for the theoretical optimum: isOmegaOpt is 1 in its row, and
% lambdaMin, lambdaMax (the extreme eigenvalues of P = B*A), omegaOpt and
% the time and peak memory of computing them are repeated in every row.
    names = {'x1','y1','x2','y2','a','n','m','h','study','N','NC', ...
             'omega','maxSweeps','tol','nRepeats','nThreads','nWorkers','c','peak','width', ...
             'NShared','overlapAmplification','overlapResidualInitial','overlapResidualRatio', ...
             'time_build','mem_build','time_direct','mem_direct','relres_direct', ...
             'err_addSchwarz','time_addSchwarz','iters_addSchwarz','mem_addSchwarz', ...
             'relres_addSchwarz','status_addSchwarz', ...
             'isOmegaOpt','lambdaMin','lambdaMax','omegaOpt','time_eigs','mem_eigs'};
end

function printResults(results,t,nCases)
% Print the cumulative table, including pending rows. The CSV also holds
% fixed geometry, setup/direct results and overlap diagnostics.
    rule = repmat('=',1,114);
    fprintf('\n%s\nCase %d of %d: additive Schwarz\n%s\n',rule,t,nCases,rule);
    fprintf('%9s %9s %10s %12s %12s %9s %7s %10s %12s\n', ...
        'omega','cap','time (s)','err','relres','sweeps','status','peak (GB)','shared ratio');
    for r = 1:height(results)
        mark = '';
        if results.isOmegaOpt(r) == 1
            mark = '  <- theoretical optimum';
        end
        fprintf('%9.4g %9g %10.4g %12.3e %12.3e %9g %7g %10.3g %12.3e%s\n', ...
            results.omega(r),results.maxSweeps(r),results.time_addSchwarz(r), ...
            results.err_addSchwarz(r),results.relres_addSchwarz(r), ...
            results.iters_addSchwarz(r),results.status_addSchwarz(r), ...
            results.mem_addSchwarz(r),results.overlapResidualRatio(r),mark);
    end
    fprintf('%s\n',rule);
end

function saveSummary(results,n,m,tol,memBudgetGB,folder,formats,fileName)
% Same five performance panels as the geometry driver, with a sixth panel
% for status. Filled diamonds are converged; hollow diamonds are not.
% Failed/nonfinite metrics are omitted from log panels, but failed cases
% remain visible in the status panel. Vertical line marks omega = 1. The
% theoretical optimum omega's run is ringed in black, with a dotted line
% at omega_opt in every panel.
    fig = figure('Visible','off','Position',[50,50,1800,850], ...
        'Name','Additive Schwarz relaxation study');
    cleanup = onCleanup(@() closeIfValid(fig)); %#ok<NASGU>
    colors = lines(5);
    asColor = colors(5,:);
    optColor = [0 0 0];
    x = results.omega;
    status = results.status_addSchwarz;
    opt = find(results.isOmegaOpt == 1 & isfinite(x),1);
    omegaOpt = NaN;
    if ~isempty(opt)
        omegaOpt = x(opt);
    end
    legendNames = {'Converged','Not converged','Failed','Theoretical \omega_{opt}'};
    metrics = {'time_addSchwarz','err_addSchwarz','relres_addSchwarz', ...
               'iters_addSchwarz','mem_addSchwarz'};
    yLabels = {'Time (s)','||u-u_{direct}||_2 / ||u_{direct}||_2', ...
               '||b-Au||_2 / ||b||_2','Sweeps','Peak memory (GB)'};
    titles = {'Run time (setup included)','Relative error','True relative residual', ...
              'Iterations','Peak memory'};
    for q = 1:5
        ax = subplot(2,3,q,'Parent',fig);
        hold(ax,'on');
        vals = results.(metrics{q});
        vals(~isfinite(vals)) = NaN;
        if q ~= 4, vals(vals <= 0) = NaN; end
        good = vals; good(status ~= 1) = NaN;
        bad = vals; bad(status ~= 0) = NaN;
        failed = vals; failed(status ~= -1) = NaN;
        g = plot(ax,x,good,'d','LineStyle','none','Color',asColor, ...
            'MarkerFaceColor',asColor,'MarkerSize',7);
        b = plot(ax,x,bad,'d','LineStyle','none','Color',asColor, ...
            'MarkerFaceColor','none','MarkerSize',7);
        f = plot(ax,x,failed,'x','LineStyle','none','Color',asColor,'MarkerSize',7);
        o = gobjects(0);
        if ~isempty(opt) && isfinite(vals(opt))
            o = plot(ax,omegaOpt,vals(opt),'o','LineStyle','none','Color',optColor, ...
                'MarkerSize',13,'LineWidth',1.25);
        end
        if q ~= 4, set(ax,'YScale','log'); end
        if q == 3
            yline(ax,tol,'--','Tolerance','HandleVisibility','off');
        elseif q == 4
            plot(ax,x,results.maxSweeps,':','Color',[0.5 0.5 0.5], ...
                'HandleVisibility','off');
        elseif q == 5
            yline(ax,memBudgetGB,'--',sprintf('%g GB budget',memBudgetGB), ...
                'Color',[0.5 0.5 0.5],'HandleVisibility','off');
            mem = [vals;memBudgetGB]; mem = mem(isfinite(mem) & mem > 0);
            ylim(ax,[min(mem)/1.5,max(mem)*1.5]);
        end
        title(ax,titles{q}); ylabel(ax,yLabels{q});
        if q == 1
            legend(ax,[g,b,f,o],legendNames(1:3+numel(o)),'Location','best');
        end
        omegaAxis(ax,x,omegaOpt);
    end
    ax = subplot(2,3,6,'Parent',fig);
    hold(ax,'on');
    plot(ax,x(status == 1),status(status == 1),'d','Color',asColor,'MarkerFaceColor',asColor);
    plot(ax,x(status == 0),status(status == 0),'d','Color',asColor,'MarkerFaceColor','none');
    plot(ax,x(status == -1),status(status == -1),'x','Color',asColor);
    if ~isempty(opt) && isfinite(status(opt))
        plot(ax,omegaOpt,status(opt),'o','LineStyle','none','Color',optColor, ...
            'MarkerSize',13,'LineWidth',1.25);
    end
    ylim(ax,[-1.5 1.5]); yticks(ax,[-1 0 1]);
    yticklabels(ax,{'Failed','Not converged','Converged'});
    title(ax,'Convergence status');
    omegaAxis(ax,x,omegaOpt);
    titleText = sprintf('Additive Schwarz relaxation study, n = %d, m = %d (h = %.3g)',n,m,1/n);
    if isfinite(omegaOpt)
        titleText = sprintf('%s; theoretical \\omega_{opt} = %.4g',titleText,omegaOpt);
    end
    sgtitle(fig,titleText);
    saveFigure(fig,folder,fileName,formats);
end

function omegaAxis(ax,x,omegaOpt)
    xline(ax,1,'--','\omega = 1','Color',[0.5 0.5 0.5],'HandleVisibility','off');
    if isfinite(omegaOpt)
        xline(ax,omegaOpt,':','\omega_{opt}','Color',[0 0 0],'HandleVisibility','off');
    end
    lo = min([x;1]); hi = max([x;1]);
    pad = max(0.025,0.04*(hi-lo));
    xlim(ax,[lo-pad,hi+pad]);
    xlabel(ax,'\omega'); grid(ax,'on'); box(ax,'on');
end

function [out,tBest] = timeRuns(fun,nOut,nRepeats)
% Return the fastest repetition and its matching outputs.
    out = cell(1,nOut);
    tBest = inf;
    for r = 1:nRepeats
        trial = cell(1,nOut);
        tStart = tic;
        [trial{1:nOut}] = fun();
        elapsed = toc(tStart);
        if elapsed < tBest
            out = trial;
            tBest = elapsed;
        end
        clear trial
    end
end

function [lambdaMin,lambdaMax,flag] = schwarzSpectrum(A,Jk)
% The smallest and largest eigenvalues of P = B*A, the operator one sweep of
% additive Schwarz applies, where B = sum_k R_k'*inv(A(Jk{k},Jk{k}))*R_k is
% the correction addSchwarz.m computes (same subdomains, same Cholesky
% factorizations). P is self-adjoint in the A-inner product, so its
% eigenvalues are real and positive. eigs finds each end of the spectrum
% with Krylov iterations; each iteration applies P once (a product with A
% and one solve per subdomain). The transposed factors are formed once
% here, rather than by L{k}'\ in every application. flag is 0 when both
% eigenvalues reached eigs's tolerance.
    N = size(A,1);
    K = numel(Jk);
    L = cell(1,K);
    U = cell(1,K);
    p = cell(1,K);
    for k = 1:K
        [L{k},fail,p{k}] = chol(A(Jk{k},Jk{k}),'lower','vector');
        if fail ~= 0
            error('A(Jk{%d},Jk{%d}) is not positive definite', k, k);
        end
        U{k} = L{k}';
    end
    applyP = @(x) applyB(A*x,Jk,L,U,p);
    oldRng = rng;          % a fixed start vector, so runs are repeatable,
    rng(0);                % without changing the caller's random numbers
    v0 = randn(N,1);
    rng(oldRng);
    opts = {'IsFunctionSymmetric',false,'Tolerance',1e-8,'MaxIterations',500, ...
            'SubspaceDimension',min(30,N-1),'StartVector',v0,'FailureTreatment','keep'};
    [~,dMax,flagMax] = eigs(applyP,N,1,'largestreal',opts{:});
    [~,dMin,flagMin] = eigs(applyP,N,1,'smallestreal',opts{:});
    lambdaMax = real(dMax);
    lambdaMin = real(dMin);
    flag = max(flagMax,flagMin);
    if ~(isfinite(lambdaMin) && isfinite(lambdaMax) && 0 < lambdaMin && lambdaMin <= lambdaMax)
        error('eigs returned lambdaMin = %g, lambdaMax = %g', lambdaMin, lambdaMax);
    end
end

function y = applyB(r,Jk,L,U,p)
% y = B*r: the sum over the subdomains of the local solves
% A(Jk{k},Jk{k}) \ r(Jk{k}), with the Cholesky factors L{k}, U{k} = L{k}'
% and their permutation vectors p{k}, as in addSchwarz.m
    y = zeros(size(r));
    for k = 1:numel(Jk)
        rk = r(Jk{k});
        z = U{k}\(L{k}\rk(p{k}));
        dk = zeros(size(rk));
        dk(p{k}) = z;
        y(Jk{k}) = y(Jk{k})+dk;
    end
end

%% Shared helper functions (unchanged from both supplied drivers)
function results = checkpoint(csvFile, saveCSV, domainCol, res, colNames, t)
% The first t rows of the results as a table (the text column 'domain',
% then the numeric columns of res) and, if saveCSV, written to csvFile:
% first to a temporary file, which then replaces csvFile, so the CSV is
% never left half-written. A failed write is reported but doesn't stop
% the run.
    rows = 1:t;
    results = [table(domainCol(rows), 'VariableNames', {'domain'}), ...
               array2table(res(rows, :), 'VariableNames', colNames)];
    if ~saveCSV
        return
    end
    tmp = [tempname(fileparts(csvFile)) '.csv'];
    try
        writetable(results, tmp);
        [ok, msg] = movefile(tmp, csvFile, 'f');
        if ~ok
            error('%s', msg);
        end
    catch err
        fprintf('   Could not write %s: %s\n', csvFile, err.message);
        if isfile(tmp)
            delete(tmp);
        end
    end
end

function [relErr, relres, status] = assessSolution(u, uRef, A, b, tol, flag)
% How good a solution u of A*u = b is:
%   relErr = ||u - uRef||_2 / ||uRef||_2, the error relative to the direct
%            solve uRef (NaN without one),
%   relres = ||b - A*u||_2 / ||b||_2, the true relative residual (absolute
%            when b = 0),
%   status = 1 converged (relres <= tol, and flag == 0, where flag is
%            pcg's flag and 0 for the other methods), 0 not converged,
%            -1 not a finite real vector of the right size (relErr and
%            relres are then NaN).
    relErr = NaN;
    relres = NaN;
    status = -1;
    if ~(isnumeric(u) && isreal(u) && numel(u) == numel(b) && all(isfinite(u(:))))
        return
    end
    u = u(:);
    bNorm = norm(b, 2);
    if bNorm == 0
        bNorm = 1;
    end
    relres = norm(b - A*u, 2) / bNorm;
    status = double(relres <= tol && flag == 0);
    if ~isempty(uRef)
        relErr = norm(u - uRef, 2) / norm(uRef, 2);
    end
end

function plotSolution(u, A, b, I1, I2, Gamma, J1, J2, x1, y1, x2, y2, a, n, m, c, ...
                      sourceFcn, reference, label, domainName, folder, fileName, ...
                      formats, statsFile)
% Plots one method's solution u with visualizeMySolution (reference holds
% the A\b solution and its run time, so it isn't solved again), saves the
% figure in folder as fileName.<format> and closes it; the figure is
% hidden the whole time. What visualizeMySolution prints is added to
% statsFile under a heading, instead of going to the console and the log.
% A failure is reported but doesn't stop the run, and any figure it left
% behind is closed.
    oldFigures = findall(groot, 'Type', 'figure');
    try
        [fig, stats, printed] = visualizeQuietly(u, A, b, I1, I2, Gamma, J1, J2, ...
                                                 x1, y1, x2, y2, a, n, m, c, sourceFcn, ...
                                                 [], [], [], [], [], reference);
        appendText(statsFile, sprintf('\n========== %s: %s, n = %d, m = %g ==========\n%s', ...
                                      label, domainName, n, m, printed));
        fig.Name = sprintf('%s: %s, n = %d, m = %g', label, domainName, n, m);
        sgtitle(fig, sprintf('%s: %s, n = %d, m = %g (N = %d)', label, domainName, n, m, ...
                             stats.numUnknowns), 'FontSize', 16, 'FontWeight', 'bold');
        saveFigure(fig, folder, fileName, formats);
    catch err
        fprintf('   %s, %s, n = %d: plotting failed: %s\n', label, domainName, n, err.message);
    end
    newFigures = findall(groot, 'Type', 'figure');
    for i = 1:numel(newFigures)
        if ~any(newFigures(i) == oldFigures)
            closeIfValid(newFigures(i));
        end
    end
end

function [fig, stats, printed] = visualizeQuietly(varargin)
% Calls visualizeMySolution(varargin{:}) and returns what it prints as
% text, instead of printing it.
    fig = [];
    stats = [];
    printed = evalc('[fig, stats] = visualizeMySolution(varargin{:});');
end

function appendText(file, txt)
% Adds txt to the end of file; a failed write is reported but doesn't stop
% the run.
    fid = fopen(file, 'a');
    if fid < 0
        fprintf('   Could not write %s\n', file);
        return
    end
    fprintf(fid, '%s', txt);
    fclose(fid);
end

function saveFigure(fig, folder, name, formats)
% Saves fig in folder as name.<ext> for each extension in formats: 'fig'
% writes a MATLAB figure file, and any other extension (png, jpg, pdf, ...)
% goes through exportgraphics. Each file is written to a temporary name and
% then moved into place, so it is never left half-written. The figure
% stays hidden: before a .fig file is written, the figure gets a CreateFcn
% that shows it when the file is opened later (set on an existing figure, a
% CreateFcn doesn't run, so nothing appears now).
    drawnow;
    for i = 1:numel(formats)
        file = fullfile(folder, [name '.' formats{i}]);
        tmp  = [tempname(folder) '.' formats{i}];
        try
            if strcmpi(formats{i}, 'fig')
                set(fig, 'CreateFcn', 'set(gcbo,''Visible'',''on'')');
                savefig(fig, tmp);
            else
                exportgraphics(fig, tmp, 'Resolution', 150);
            end
            [ok, msg] = movefile(tmp, file, 'f');
            if ~ok
                error('Could not save %s: %s', file, msg);
            end
        catch err
            if isfile(tmp)
                delete(tmp);
            end
            rethrow(err);
        end
    end
end

function closeIfValid(fig)
% Closes fig if it is still an open figure.
    if ~isempty(fig) && isgraphics(fig, 'figure')
        close(fig);
    end
end

function ok = resetPeakMemory()
% Resets the peak memory of this MATLAB process (VmHWM in /proc/self/status)
% to its current memory use, so that peakMemoryGB reports the peak from
% here on. Needs Linux 4.0 or later; returns false where that isn't possible.
    ok = false;
    fid = fopen('/proc/self/clear_refs', 'w');
    if fid < 0
        return
    end
    fprintf(fid, '5');
    ok = fclose(fid) == 0;
end

function gb = peakMemoryGB()
% Peak memory of this MATLAB process since the last resetPeakMemory, in GB
% as Linux reports it (1 GB = 1024^3 bytes); NaN where it can't be read.
    gb = NaN;
    fid = fopen('/proc/self/status', 'r');
    if fid < 0
        return
    end
    status = fread(fid, Inf, '*char')';
    fclose(fid);
    tok = regexp(status, 'VmHWM:\s*(\d+)', 'tokens', 'once');
    if ~isempty(tok)
        gb = str2double(tok{1}) / 2^20;     % the file gives kB
    end
end

function copyToDrive(src, dst)
% Copies every file under the folder src to the same place under dst,
% skipping files that dst already has with the same size and a time no
% older. Does nothing when dst is empty; a failed copy is reported but
% doesn't stop the run.
    if isempty(dst)
        return
    end
    try
        top = dir(src);
        srcPath = top(1).folder;            % src as dir writes it
        files = dir(fullfile(src, '**', '*'));
        files = files(~[files.isdir]);
        for i = 1:numel(files)
            source = fullfile(files(i).folder, files(i).name);
            target = fullfile(dst, extractAfter(source, [srcPath filesep]));
            old = dir(target);
            if isempty(old) || old(1).bytes ~= files(i).bytes || old(1).datenum < files(i).datenum
                targetFolder = fileparts(target);
                if ~isfolder(targetFolder)
                    mkdir(targetFolder);
                end
                copyfile(source, target);
            end
        end
    catch err
        fprintf('   Could not copy the results to %s: %s\n', dst, err.message);
    end
end