%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%% AI-GENERATED DRIVER %%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Lab2DGeometryDriver.m
% Compare pcg (incomplete Cholesky preconditioner), substructuring (S formed
% explicitly) and multiplicative and additive Schwarz on composite domains
% built by Lap2DTshape, at each n in nList, with the Schwarz overlap
% m = overlap*n grid layers (the overlap rule of Lab2DTDriver's study 1).
% The method settings, timing, thread limits, peak-memory measurement,
% output folders, figure handling and CSV columns are the same as in
% Lab2DTDriver, so the two CSVs can be stacked; each row starts with its
% geometry (domain, x1, y1, x2, y2, a).
% A\b is the reference for every error, computed (and timed) once per case.
% The CSV, the console table and the plots are saved after each method, so
% an interrupted run keeps what it finished. Only the current system, the
% direct reference and the current method's solution are kept in memory.
% Each run gets its own folder, named by runName (with the date and time,
% to the minute, added unless addTimestamp is false), holding runName.csv,
% the plots in runName_plots, a log of everything printed in
% runName_log.txt and what visualizeMySolution prints for each solution
% plot (the errors against A\b in several norms, residuals and subdomain
% sizes) in runName_solution_stats.txt. It is written locally ('DD results'
% in the current folder, by default), and after every case its new and
% changed files are copied to the same folder in your MATLAB Drive.
% No figure window ever opens: every figure is drawn hidden, saved (.png
% and .fig; the .fig files open visible) and closed.
% pcg, substructuring and both Schwarz methods run on nThreads computational
% threads, with nThreads thread workers for the parfor loops; building the
% system, A\b and the plots use all cores. Peak memory needs Linux;
% elsewhere those columns stay empty.
% Compatible with the latest 925-line visualizeMySolution supplied
% on 2026-11-28: 23 inputs, 3 outputs, explicit axes, invisible figures.
% The visualizer itself is not modified by this driver.
% The source is centred on the middle of the interface, (a + x2/2, y1), and
% every iterative method (pcg and both Schwarz methods) starts from a zero
% initial guess.

clear; clc;

%% Settings
runName = 'massive_geometry_test';   % names this run's folder and files,
                                   % e.g. 'Nov_28_Overnight_Geometry_Test'
addTimestamp = true;   % add the date and time (to the minute) to the folder name, so no run
                       % overwrites another; false: a folder of the same name is reused, its
                       % CSV and plots are overwritten and its logs are added to

% Each row is {name, x1, y1, x2, y2, a}. Every geometry has area 12 and an
% interface of length 2, except the two squares (area 8). a = 0.5 and 1.5
% need the Lap2DTshape that allows a non-integer a (with n*a whole).
geoms = {
    'L-shape',       4, 2, 2, 2, 0
    'Asymmetric T',  4, 2, 2, 2, 0.5
    'T-shape',       4, 2, 2, 2, 1
    'Rectangle',     2, 3, 2, 3, 0
    'Two squares',   2, 2, 2, 2, 0 % Inconsistent area, but for reference
    'Tall-stem T',   3, 2, 2, 3, 0.5
    'Short-stem T',  5, 2, 2, 1, 1.5
    'Wide T',        8, 1, 2, 2, 3
};

% Every geometry is run at one n before the next n starts, smallest n
% first. Each geometry has about 12n^2 unknowns (the two squares 8n^2):
% about 19.7 million at n = 1280, the size of Lab2DTDriver's largest case,
% which fits the 29 GB memory budget.
nList = [16 32 64 128 256 512 768 1024 1152 1280];
overlap = 0.25;    % m = overlap*n grid layers, as in study 1 of Lab2DTDriver
peak = 1;
width = 1;
sourceOnInterface = true;   % centre the source on the middle of the interface, (a + x2/2, y1)
c = 1;             % Dirichlet value on the outer boundary

cgTol = 1e-10;     % tolerance for pcg and the Schwarz iterations
maxIter = 8000;    % iteration limit for pcg and both Schwarz methods, as in Lab2DTDriver:
                   % a safety stop above what any of them needs
omega = 0.5;       % relaxation parameter for additive Schwarz, as in Lab2DTDriver
nRepeats = 2;      % timed runs per method; the fastest is kept
useParallel = true;   % run the parfor loops on a thread pool (Parallel Computing Toolbox)
nThreads = 2;      % thread workers in that pool (one per subdomain), and the
                   % computational threads of pcg, substructuring and both
                   % Schwarz methods; A\b gets all of them
quickTest = false; % true: run only the smallest n, for every geometry

saveCSV = true;       % write the results table to runName.csv after every method
makePlots = true;     % per-n summary: run time, error, residual, iterations and peak memory
memBudgetGB = 29;     % memory budget, drawn on the memory panel
visualize = true;     % plot each method's solution with visualizeMySolution
plotFormats = {'png','fig'};   % file types each figure is saved as
localRoot = '';       % local folder for each run's results; '' = 'DD results' in the current folder
resultsRoot = '';     % MATLAB Drive folder they are copied to; '' = 'DD results' in your MATLAB Drive

opts.type = 'ict';    % pcg's incomplete Cholesky preconditioner, as in Lab2DTDriver
opts.droptol = 1e-3;
validateattributes(nRepeats,{'numeric'},{'scalar','integer','positive'});
if quickTest
    nList = nList(1);
end

%% Output folders: one per run, written locally and copied to MATLAB Drive
% Every file is written to the local folder first, so the results are kept
% even if MATLAB Drive is unavailable; after every case the new and changed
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
    fprintf('and are copied after every case to %s\n',driveDir);
end
tAll = tic;

%% Parallel pool and compatibility checks
% A thread pool with exactly nThreads workers, as in Lab2DTDriver. Any other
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
        warning('Lab2DGeometryDriver:noPool','Could not start a thread pool: %s',err.message);
    end
end
maxNumCompThreads('automatic');      % all cores, undoing any limit left from an earlier run
allCompThreads = maxNumCompThreads;  % for building the systems, A\b and the plots
fprintf(['Thread workers: %d (0 means no pool). Computational threads: %d for building the ' ...
         'systems, A\\b and the plots; %d for pcg, substructuring and both Schwarz methods\n'], ...
        nWorkers,allCompThreads,nThreads);
assert(nargout('multSchwarz') >= 2 || nargout('multSchwarz') < 0, ...
    'multSchwarz must return [u,iter].');
assert(nargout('addSchwarz') >= 2 || nargout('addSchwarz') < 0, ...
    'addSchwarz must return [u,iter].');

%% Initialize the study
[gIdx,nIdx] = ndgrid(1:size(geoms,1),1:numel(nList));
nCol = nList(nIdx);
cases = [gIdx(:),nCol(:)];          % smallest n first, every geometry at each n
nCases = size(cases,1);
domainCol = geoms(cases(:,1),1);    % the CSV's 'domain' column
methodTags = {'pcg','Substructuring','multSchwarz','addSchwarz'};   % as in the column names
methodLabels = {'pcg (ichol)','Substructuring','Multiplicative Schwarz','Additive Schwarz'};
shortLabels = {'pcg','Sub','MS','AS'};

% The same columns as Lab2DTDriver's CSV (see csvColumns), after the text
% column 'domain', so the two CSVs can be stacked
colNames = csvColumns();
col = cell2struct(num2cell(1:numel(colNames)),colNames,2);   % col.time_pcg = that column's index
res = nan(nCases,numel(colNames));
results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,0);

fprintf(['\nerr = ||u - A\\b||_2 / ||A\\b||_2; relres = ||b - A*u||_2 / ||b||_2 (absolute if ' ...
         'b = 0); times in seconds (setup included), fastest of %d runs\n'],nRepeats);
fprintf(['status: 1 converged, 0 not converged, -1 failed, NaN not run; peak = the most ' ...
         'memory MATLAB used in the case, in GB (the peak of each step is in the CSV)\n']);

%% Warm-up (outside timing): the first call of each code path is slower
[A0,b0,I10,I20,Gamma0,J10,J20] = Lap2DTshape(4,2,2,2,1,2, ...
    GaussSource(2,2,peak,width),c,1);
x0 = A0\b0; %#ok<NASGU>
for j = 1:numel(methodTags)
    try
        solveMethod(methodTags{j},A0,b0,{I10,I20},Gamma0,{J10,J20}, ...
            cgTol,maxIter,omega,opts);
    catch err
        fprintf('Warm-up for %s failed: %s\n',methodLabels{j},err.message);
    end
end
clear A0 b0 x0 I10 I20 Gamma0 J10 J20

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

%% Numerical experiments
for t = 1:nCases
    [name,x1,y1,x2,y2,a] = geoms{cases(t,1),:};
    n = cases(t,2);
    m = overlap*n;
    h = 1/n;
    % study = 1: m = overlap*n, the overlap rule of Lab2DTDriver's study 1
    res(t,[col.x1,col.y1,col.x2,col.y2,col.a,col.n,col.m,col.h,col.study]) = ...
        [x1,y1,x2,y2,a,n,m,h,1];
    fprintf('\n\n%s\nCase %d of %d: %s, n = %d, m = %g\n%s\n', ...
        repmat('=',1,80),t,nCases,name,n,m,repmat('=',1,80));
    results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,t);

    % Build the system, once for every method. Its time is recorded in its
    % own column and is part of no method's run time.
    resetMem();
    try
        gridVals = [n*[x1,y1,x2,y2,a],m];
        assert(all(abs(gridVals-round(gridVals)) <= 1e-9), ...
            'Discretization parameters must be integers in grid units.');
        sourceFcn = makeSource(x1,y1,x2,a,peak,width,sourceOnInterface);
        tBuild = tic;
        [A,b,I1,I2,Gamma,J1,J2] = Lap2DTshape(x1,y1,x2,y2,a,n,sourceFcn,c,m);
        res(t,col.time_build) = toc(tBuild);
    catch err
        res(t,col.mem_build) = memPeak();
        fprintf('Assembly failed: %s\n',err.message);
        clear A b I1 I2 Gamma J1 J2
        results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,t);
        printResults(results,t,nCases,shortLabels,methodTags,'Assembly failed');
        copyToDrive(runDir,driveDir);
        continue
    end
    res(t,col.mem_build) = memPeak();
    N = size(A,1);
    res(t,[col.N,col.NC]) = [N,numel(Gamma)];
    results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,t);

    % Reference: a direct solve of the whole system on all cores, timed as
    % in Lab2DTDriver; every error is against it
    uRef = [];
    resetMem();
    try
        [out,tDirect] = timeRuns(@() A\b,1,nRepeats);
        uRef = out{1};
        clear out
        assert(isreal(uRef) && numel(uRef) == N && all(isfinite(uRef(:))), ...
            'Direct reference is invalid or nonfinite.');
        uRef = uRef(:);
        res(t,col.time_direct) = tDirect;
    catch err
        uRef = [];
        fprintf('Direct reference unavailable: %s. Errors will be NaN.\n',err.message);
    end
    clear out
    res(t,col.mem_direct) = memPeak();
    results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,t);

    Ik = {I1,I2};
    Jk = {J1,J2};

    %% Process one method at a time
    for j = 1:numel(methodTags)
        tag = methodTags{j};
        fprintf('\nRunning %s: %s, n = %d\n',methodLabels{j},name,n);
        u = [];
        status = -1;
        maxNumCompThreads(nThreads);   % the compared method runs on nThreads threads
        resetMem();
        try
            [out,tRun] = timeRuns(@() solveMethod(tag, ...
                A,b,Ik,Gamma,Jk,cgTol,maxIter,omega,opts),3,nRepeats);
            [u,iter,flag] = out{:};
            clear out
            [relErr,relres,status] = assessSolution(u,uRef,A,b,cgTol,flag);
            res(t,[col.(['err_' tag]),col.(['time_' tag]),col.(['relres_' tag]), ...
                   col.(['status_' tag])]) = [relErr,tRun,relres,status];
            if isfield(col,['iters_' tag])
                res(t,col.(['iters_' tag])) = iter;
            end
            if strcmp(tag,'pcg')
                res(t,col.flag_pcg) = flag;
            end
            if status ~= 1
                fprintf('%s did not pass the convergence checks (relative residual %.3e).\n', ...
                    methodLabels{j},relres);
            end
        catch err
            status = -1;
            res(t,col.(['status_' tag])) = -1;
            fprintf('%s failed: %s\n',methodLabels{j},err.message);
        end
        res(t,col.(['mem_' tag])) = memPeak();
        maxNumCompThreads(allCompThreads);   % all cores again, for the plots and the next A\b
        clear out

        % Save the results so far before plotting, even after a failure
        results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,t);
        printResults(results,t,nCases,shortLabels,methodTags,methodLabels{j});

        % Redraw this n's summary; the summaries of earlier n are kept
        if makePlots
            try
                saveSummary(results,geoms,n,methodTags,methodLabels,memBudgetGB, ...
                    plotDir,plotFormats);
            catch err
                fprintf('Summary plotting failed: %s\n',err.message);
            end
        end

        % Plot this method's solution before the next method starts
        if visualize && status ~= -1
            if isempty(uRef)
                fprintf('Solution plot skipped: no direct reference.\n');
            else
                reference = struct('uDirect',uRef,'directSolveTime',res(t,col.time_direct));
                fileName = sprintf('%s_n%04d_%s',regexprep(lower(name),'[^a-z0-9]+','_'),n,tag);
                plotSolution(u,A,b,I1,I2,Gamma,J1,J2,x1,y1,x2,y2,a,n,m,c,sourceFcn, ...
                    reference,methodLabels{j},name,plotDir,fileName,plotFormats,statsFile);
                clear reference
            end
        end

        % No solution of a finished method is kept
        clear u iter flag relErr relres
        fprintf('%s checkpoint complete.\n',methodLabels{j});
    end

    % Copy this case's new and changed files (CSV, logs, plots) to MATLAB
    % Drive, then free everything of this case before the next assembly
    copyToDrive(runDir,driveDir);
    clear A b I1 I2 Gamma J1 J2 Ik Jk uRef sourceFcn
    fprintf('\nCase %d of %d completed.\n\n',t,nCases);
end

%% Final results (the CSV and plots were already saved after every method)
results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,nCases);
printResults(results,nCases,nCases,shortLabels,methodTags,'FINAL RESULTS');
fprintf('\nTotal time: %.2f h. All results for this run are in %s\n',toc(tAll)/3600,runDir);
if ~isempty(driveDir)
    fprintf('and in %s\n',driveDir);
end
diary off
copyToDrive(runDir,driveDir);          % the finished log

%% Local functions of this driver
function printResults(results,t,nCases,labels,tags,stage)
% Prints the whole table so far, including rows still in progress: A\b's
% time, then each method's time, error, residual, iterations and status,
% then the case's peak memory (GB) and pcg's flag.
    tableWidth = 267;
    rule = repmat('=',1,tableWidth);
    fprintf('\n\n%s\nCase %d of %d: %s\n%s\n',rule,t,nCases,stage,rule);
    fprintf('%-13s %5s %5s %10s %6s | %9s |','domain','n','m','N','NC','A\b');
    for j = 1:numel(labels), fprintf(' %-46s |',labels{j}); end
    fprintf(' %6s %6s\n','peak','pcg');
    fprintf('%-43s | %9s |','','time');
    for j = 1:numel(labels)
        fprintf(' %10s %10s %10s %6s %6s |','time','err','relres','iters','status');
    end
    fprintf(' %6s %6s\n','GB','flag');
    fprintf('%s\n',repmat('-',1,tableWidth));
    memNames = [{'mem_build','mem_direct'},strcat('mem_',tags)];
    for r = 1:height(results)
        fprintf('%-13s %5g %5g %10d %6d | %9.4g |',results.domain{r}, ...
            results.n(r),results.m(r),results.N(r),results.NC(r),results.time_direct(r));
        for j = 1:numel(tags)
            names = strcat({'time_','err_','relres_','iters_','status_'},tags{j});
            vals = nan(1,5);
            for q = 1:5
                if ismember(names{q},results.Properties.VariableNames)
                    vals(q) = results.(names{q})(r);
                end
            end
            fprintf(' %10.4g %10.2e %10.2e %6g %6g |',vals);
        end
        fprintf(' %6.1f %6g\n',max(results{r,memNames}),results.flag_pcg(r));
    end
    fprintf('%s\n\n',rule);
end

function saveSummary(results,geoms,n,tags,labels,memBudgetGB,folder,formats)
% One summary per n, redrawn after each method: for every geometry, the run
% time, error, true relative residual and iterations of each method (filled
% markers: converged; hollow: not converged), and the peak memory of A\b and
% of each method, with the memory budget. The colours and markers are those
% of Lab2DTDriver's summary. The figure stays hidden, and it is saved and
% closed even if saving throws an error.
    rows = results(results.n == n,:);
    if isempty(rows), return; end
    domainNames = geoms(:,1)';
    [~,pos] = ismember(rows.domain,domainNames);
    lineColors = lines(5);           % A\b, then the four methods
    markers = {'o','s','^','d'};
    dodge = [-0.18,-0.06,0.06,0.18];
    metrics = {'time','err','relres','iters'};
    yLabels = {'Time (s)','||u-u_{direct}||_2 / ||u_{direct}||_2', ...
               '||b-Au||_2 / ||b||_2','Iterations'};
    titles = {'Run time','Relative error','True relative residual','Iterations'};
    fig = figure('Visible','off','Position',[50,50,1800,850], ...
        'Name',sprintf('Geometry summary, n = %d',n));
    cleanup = onCleanup(@() closeIfValid(fig)); %#ok<NASGU>
    for q = 1:4
        ax = subplot(2,3,q,'Parent',fig);
        hold(ax,'on');
        methods = 1:4;
        if q == 4, methods = [1,3,4]; end      % substructuring doesn't iterate
        hh = gobjects(numel(methods),1);
        for k = 1:numel(methods)
            j = methods(k);
            vals = rows.([metrics{q} '_' tags{j}]);
            status = rows.(['status_' tags{j}]);
            vals(status == -1 | isnan(status) | ~isfinite(vals)) = NaN;
            if q ~= 4, vals(vals <= 0) = NaN; end
            good = vals; good(status ~= 1) = NaN;
            bad = vals; bad(status ~= 0) = NaN;
            hh(k) = plot(ax,pos+dodge(j),good,markers{j}, ...
                'LineStyle','none','Color',lineColors(j+1,:), ...
                'MarkerFaceColor',lineColors(j+1,:),'MarkerSize',7);
            plot(ax,pos+dodge(j),bad,markers{j}, ...
                'LineStyle','none','Color',lineColors(j+1,:), ...
                'MarkerFaceColor','none','MarkerSize',7,'HandleVisibility','off');
        end
        if q ~= 4, set(ax,'YScale','log'); end
        ylabel(ax,yLabels{q});
        title(ax,titles{q});
        legend(ax,hh,labels(methods),'Location','best');
        domainAxis(ax,domainNames);
    end

    % Peak memory of A\b and of each method, with the memory budget
    ax = subplot(2,3,5,'Parent',fig);
    hold(ax,'on');
    memNames = [{'mem_direct'},strcat('mem_',tags)];
    memMarkers = [{'v'},markers];
    memDodge = [-0.24,-0.12,0,0.12,0.24];
    hh = gobjects(numel(memNames),1);
    for k = 1:numel(memNames)
        vals = rows.(memNames{k});
        vals(~isfinite(vals) | vals <= 0) = NaN;
        hh(k) = plot(ax,pos+memDodge(k),vals,memMarkers{k}, ...
            'LineStyle','none','Color',lineColors(k,:), ...
            'MarkerFaceColor',lineColors(k,:),'MarkerSize',7);
    end
    yline(ax,memBudgetGB,'--',sprintf('%g GB budget',memBudgetGB), ...
        'Color',[0.5 0.5 0.5],'LabelHorizontalAlignment','left');
    set(ax,'YScale','log');
    mem = [reshape(rows{:,memNames},[],1); memBudgetGB];
    mem = mem(isfinite(mem) & mem > 0);
    ylim(ax,[min(mem)/1.5,max(mem)*1.5]);      % keeps the budget line in view
    ylabel(ax,'Peak memory (GB)');
    title(ax,'Peak memory');
    legend(ax,hh,[{'A\b'},labels],'Location','best','Interpreter','none');
    domainAxis(ax,domainNames);

    sgtitle(fig,sprintf('Geometry study, n = %d (h = %.3g)',n,1/n));
    saveFigure(fig,folder,sprintf('summary_n%04d',n),formats);
end

function domainAxis(ax,domainNames)
% One tick per geometry, labelled with its name, plus grid and box.
    xticks(ax,1:numel(domainNames));
    xticklabels(ax,domainNames);
    xtickangle(ax,45);                      % eight names don't fit side by side
    xlim(ax,[0.5,numel(domainNames)+0.5]);
    grid(ax,'on'); box(ax,'on');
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

function [u,iter,flag] = solveMethod(tag,A,b,Ik,Gamma,Jk,tol,maxIter,omega,opts)
% Runs one method, setup included. iter is NaN for substructuring; flag is
% pcg's flag, and 0 for the other methods.
    iter = NaN;
    flag = 0;
    switch tag
        case 'pcg'
            [u,iter,flag] = solveICCG(A,b,tol,maxIter,opts);
        case 'Substructuring'
            u = Substructuring(A,b,Ik,Gamma,false);
        case 'multSchwarz'
            [u,iter] = multSchwarz(A,b,Jk,tol,maxIter,zeros(size(b)));
        case 'addSchwarz'
            [u,iter] = addSchwarz(A,b,Jk,tol,maxIter,zeros(size(b)),omega);
        otherwise
            error('Unknown method: %s',tag);
    end
end

function [u,iter,flag] = solveICCG(A,b,tol,maxIter,opts)
% pcg with an incomplete Cholesky preconditioner, built here so that its
% cost is part of pcg's run time.
    L = ichol(A,opts);
    [u,flag,~,iter] = pcg(A,b,tol,maxIter,L,L',zeros(size(b)));   % zero initial guess
end

function sourceFcn = makeSource(x1,y1,x2,a,peak,width,onInterface)
    if onInterface
        sourceFcn = GaussSource(a+x2/2,y1,peak,width);
    else
        sourceFcn = GaussSource(x1/2,y1,peak,width);
    end
end

%% Local functions shared by Lab2DTDriver and Lab2DGeometryDriver
% The functions from here to the end of the file are the same in both
% drivers. Keep the two copies identical, so that both drivers judge,
% record, save and plot their results the same way.

function names = csvColumns()
% The numeric columns of the results CSV, after the text column 'domain'
% (the geometry's name). Both drivers write exactly these columns, so their
% CSVs can be stacked:
%   x1, y1, x2, y2, a        the geometry, as passed to Lap2DTshape
%   n, m, h, study           the grid (h = 1/n), the Schwarz overlap in grid
%                            layers and its rule (1: m = overlap*n, 2: m = 2)
%   N, NC                    the numbers of unknowns and interface unknowns
%   time_build, mem_build    building the system with Lap2DTshape
%   time_direct, mem_direct  the direct solve A\b, the reference
%   per method               err (relative to A\b), time (setup included),
%                            iters (iterative methods only), mem, relres
%                            (true relative residual) and status (1
%                            converged, 0 not converged, -1 failed);
%                            flag_pcg is pcg's flag
% Times are in seconds; memory is the peak of the MATLAB process in GB.
    names = {'x1', 'y1', 'x2', 'y2', 'a', 'n', 'm', 'h', 'study', 'N', 'NC', ...
             'time_build', 'mem_build', 'time_direct', 'mem_direct', ...
             'err_pcg', 'time_pcg', 'iters_pcg', 'mem_pcg', ...
             'relres_pcg', 'status_pcg', 'flag_pcg', ...
             'err_Substructuring', 'time_Substructuring', 'mem_Substructuring', ...
             'relres_Substructuring', 'status_Substructuring', ...
             'err_multSchwarz', 'time_multSchwarz', 'iters_multSchwarz', 'mem_multSchwarz', ...
             'relres_multSchwarz', 'status_multSchwarz', ...
             'err_addSchwarz', 'time_addSchwarz', 'iters_addSchwarz', 'mem_addSchwarz', ...
             'relres_addSchwarz', 'status_addSchwarz'};
end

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