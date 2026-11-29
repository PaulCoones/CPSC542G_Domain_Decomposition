%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%% AI-GENERATED DRIVER %%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Lap2DTOmegaDriver.m
% Test the effect of the relaxation parameter omega on additive Schwarz
% on the fixed T-shaped domain of Lap2DTDriver (study 1). The mesh, source,
% Dirichlet BCs, overlap and zero initial guess are the same for every run.
% A and b, including the overlapping subdomains, are built only once.
% A\b is computed in one timing batch (fastest of nRepeats) and is the reference
% for every error. The additive Schwarz timings include local setup.
% For two overlapping subdomains, the sum of the two A-orthogonal
% projections has largest eigenvalue 2. Thus 0 < omega < 1 guarantees
% convergence in exact arithmetic; omega = 1 is marginal, and omega > 1
% admits divergent modes. Test a few such cases with a separate sweep cap.
% The cap is recorded for each omega; do not treat reaching it as proof
% of mathematical divergence. The actual true residual determines status.
% Everything is saved progressively, with the same CSV/figure helpers,
% timing conventions and Linux peak-memory helpers as the geometry and
% mesh drivers. Each completed omega is copied to MATLAB Drive.
% Figures stay hidden, and only converged solutions are visualized.
% Save a full omega summary and a stable-range summary so divergent
% residuals do not obscure the differences between converged runs.
% No solver or visualizer is changed by this driver.
%
% Requires: Lap2DTshape.m, addSchwarz.m, GaussSource.m,
%           visualizeMySolution.m (if visualize is true).

clear; clc;

%% Settings
runName = 'omega_relaxation_test';
addTimestamp = true;

domainName = 'T-shape';
x1 = 4;
y1 = 2;
x2 = 2;
y2 = 2;
a = 1;

n = 512;                  % fixed grid, h = 1/n
overlap = 0.25;           % study 1 of Lap2DTDriver: m = overlap*n
omegaList = [0.10 0.20 0.30 0.40 0.45 0.50 0.55 0.60 0.70 0.80 ...
             0.85 0.90 0.925 0.95 0.975 0.99 1.00 1.01 1.05 1.10];
peak = 1;
width = 1;
c = 1;
cgTol = 1e-10;
maxIter = 8000;           % same cap as Lap2DTDriver for 0 < omega < 1
maxIterUnstable = 1000;   % cap for omega >= 1, to limit time on these cases
nRepeats = 3;             % fastest repetition and matching outputs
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
validateattributes(omegaList,{'numeric'},{'vector','nonempty','real','finite','positive'});
validateattributes(nRepeats,{'numeric'},{'scalar','integer','positive'});
validateattributes(maxIter,{'numeric'},{'scalar','integer','positive'});
validateattributes(maxIterUnstable,{'numeric'},{'scalar','integer','positive'});
validateattributes(nThreads,{'numeric'},{'scalar','integer','positive'});
validateattributes(cgTol,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(overlap,{'numeric'},{'scalar','real','finite','nonnegative'});
omegaList = unique(omegaList(:),'sorted');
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
res(:,col.maxSweeps) = maxIter;
res(omegaList >= 1,col.maxSweeps) = maxIterUnstable;
res(:,[col.tol,col.nRepeats,col.nThreads,col.nWorkers,col.c,col.peak,col.width]) = ...
    repmat([cgTol,nRepeats,nThreads,nWorkers,c,peak,width],nCases,1);
res(:,col.overlapAmplification) = abs(1-2*omegaList);
% Record planned cases immediately; NaN status means not yet run.
results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,nCases);
fprintf('\nFixed T-shape: n = %d, m = %d, N expected = %d, tolerance %.1e\n', ...
        n,m,(n*x1-1)*(n*y1-1)+(n*x2-1)*(n*y2-1)+n*x2-1,cgTol);
fprintf('omega values: %s\n',num2str(omegaList'));
fprintf(['Time includes setup; fastest of %d repetitions. Status: 1 converged, ' ...
         '0 not converged, -1 failed, NaN not run.\n'],nRepeats);
fprintf('Sweep caps: %d for omega < 1, %d for omega >= 1.\n',maxIter,maxIterUnstable);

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

%% Numerical experiments: one omega at a time
for t = 1:nCases
    omega = omegaList(t);
    maxSweeps = res(t,col.maxSweeps);
    fprintf('\n%s\nCase %d of %d: omega = %.4g, maxSweeps = %d\n%s\n', ...
        repmat('=',1,80),t,nCases,omega,maxSweeps,repmat('=',1,80));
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
            stableRows = results(results.omega < 1,:);
            if ~isempty(stableRows)
                saveSummary(stableRows,n,m,cgTol,memBudgetGB,plotDir,plotFormats, ...
                    'summary_omega_stable_range');
            end
        catch err
            fprintf('Summary plotting failed: %s\n',err.message);
        end
    end

    % No solution surface is meaningful for divergent or unconverged runs.
    if visualize && status == 1 && (isempty(visualizeOmega) || ...
            any(abs(visualizeOmega-omega) <= 8*eps(max(1,omega))))
        if isempty(uRef)
            fprintf('Solution plot skipped: no verified direct reference.\n');
        else
            reference = struct('uDirect',uRef,'directSolveTime',res(t,col.time_direct));
            label = sprintf('Additive Schwarz, omega = %.6g',omega);
            fileName = sprintf('n%04d_m%d_omega_%s',n,m,strrep(sprintf('%.15g',omega),'.','p'));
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
% and are repeated per row for convenience (do not sum them).
    names = {'x1','y1','x2','y2','a','n','m','h','study','N','NC', ...
             'omega','maxSweeps','tol','nRepeats','nThreads','nWorkers','c','peak','width', ...
             'NShared','overlapAmplification','overlapResidualInitial','overlapResidualRatio', ...
             'time_build','mem_build','time_direct','mem_direct','relres_direct', ...
             'err_addSchwarz','time_addSchwarz','iters_addSchwarz','mem_addSchwarz', ...
             'relres_addSchwarz','status_addSchwarz'};
end

function printResults(results,t,nCases)
% Print the cumulative table, including pending rows. The CSV also holds
% fixed geometry, setup/direct results and overlap diagnostics.
    rule = repmat('=',1,114);
    fprintf('\n%s\nCase %d of %d: additive Schwarz\n%s\n',rule,t,nCases,rule);
    fprintf('%9s %9s %10s %12s %12s %9s %7s %10s %12s\n', ...
        'omega','cap','time (s)','err','relres','sweeps','status','peak (GB)','shared ratio');
    for r = 1:height(results)
        fprintf('%9.4g %9g %10.4g %12.3e %12.3e %9g %7g %10.3g %12.3e\n', ...
            results.omega(r),results.maxSweeps(r),results.time_addSchwarz(r), ...
            results.err_addSchwarz(r),results.relres_addSchwarz(r), ...
            results.iters_addSchwarz(r),results.status_addSchwarz(r), ...
            results.mem_addSchwarz(r),results.overlapResidualRatio(r));
    end
    fprintf('%s\n',rule);
end

function saveSummary(results,n,m,tol,memBudgetGB,folder,formats,fileName)
% Same five performance panels as the geometry driver, with a sixth panel
% for status. Filled diamonds are converged; hollow diamonds are not.
% Failed/nonfinite metrics are omitted from log panels, but failed cases
% remain visible in the status panel. Vertical line marks omega = 1.
    fig = figure('Visible','off','Position',[50,50,1800,850], ...
        'Name','Additive Schwarz relaxation study');
    cleanup = onCleanup(@() closeIfValid(fig)); %#ok<NASGU>
    colors = lines(5);
    asColor = colors(5,:);
    x = results.omega;
    status = results.status_addSchwarz;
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
        if q == 1, legend(ax,[g,b,f],{'Converged','Not converged','Failed'},'Location','best'); end
        omegaAxis(ax,x);
    end
    ax = subplot(2,3,6,'Parent',fig);
    hold(ax,'on');
    plot(ax,x(status == 1),status(status == 1),'d','Color',asColor,'MarkerFaceColor',asColor);
    plot(ax,x(status == 0),status(status == 0),'d','Color',asColor,'MarkerFaceColor','none');
    plot(ax,x(status == -1),status(status == -1),'x','Color',asColor);
    ylim(ax,[-1.5 1.5]); yticks(ax,[-1 0 1]);
    yticklabels(ax,{'Failed','Not converged','Converged'});
    title(ax,'Convergence status');
    omegaAxis(ax,x);
    sgtitle(fig,sprintf('Additive Schwarz relaxation study, n = %d, m = %d (h = %.3g)',n,m,1/n));
    saveFigure(fig,folder,fileName,formats);
end

function omegaAxis(ax,x)
    xline(ax,1,'--','\omega = 1','Color',[0.5 0.5 0.5],'HandleVisibility','off');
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
