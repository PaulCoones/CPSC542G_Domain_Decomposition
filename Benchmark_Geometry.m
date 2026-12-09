%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%    AI ACKNOWLEDGEMENT     %%%
%%%    ------------------     %%%
%%%  CREATED IN PART THROUGH  %%%
%%%    THE COMBINED USE OF    %%%
%%%    CLAUDE AND CHATGPT     %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Benchmark_Geometry.m
% Geometry comparison aligned with Benchmark_Workers_Subdomains.m.
% Eight original two-subdomain geometries, fixed physical overlap, all requested
% worker counts at each mesh resolution. The source remains interface-centred.
% Shared CSV columns are kept in the same order as the reference driver.
% study=1 retains the fixed physical overlap convention used by the old driver.
% A direct reference is computed once per case on all cores; A\b is also timed
% at each p for CSV consistency but excluded from solver comparison plots.
% By default, additive Schwarz uses the previously computed omegaByGeom
% values for n = 1024 and m = 0.25*n, without recomputing the spectrum.
% If useOmegaOpt is true, eigs estimates omega once per case outside solver
% timings. Failed or unreliable estimates fall back to omegaByGeom.
% Setup/per-iteration times are estimates from a separate one-step run.
% IC-PCG uses Cartesian ordering and ICT droptol = 7e-5. Reordering is
% timed separately in the log, outside the solver timings; all other
% methods retain the original block-arrowhead ordering.
% Substructuring solves its interface system by PCG without forming S
% (substructuringCG = true, the default; its iterations go in
% iters_Substructuring) or forms S and solves it directly (false).
% Individual solution plots are made only at the first available worker count;
% CSV checkpoints and per-worker summary plots retain all worker counts.
% Requires Construct_Tshape, Construct_gaussSource, Substructuring, multSchwarz, addSchwarz,
% addSchwarzPCG and visualizeMySolution (when visualize=true).

clear; clc;

%% Settings
runName = 'updated_final_geometry_TRUE';   % names this run's folder and files,
                                   % e.g. 'Nov_28_Overnight_Geometry_Test'
addTimestamp = true;   % add the date and time (to the minute) to the folder name, so no run
                       % overwrites another; false: a folder of the same name is reused, its
                       % CSV and plots are overwritten and its logs are added to

% Each row is {name, x1, y1, x2, y2, a}. Every geometry has area 12 and an
% interface of length 2, except the two squares (area 8). a = 0.5 and 1.5
% need the Construct_Tshape that allows a non-integer a (with n*a whole).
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

% Every geometry is run at each n, then each worker count.
nList = [64 128 256 512 768 1024];
overlap = 0.25;    % m = overlap*n grid layers, as in study 1 of Benchmark_Mesh
peak = 1;
width = 1;
sourceOnInterface = true;   % centre the source on the middle of the interface, (a + x2/2, y1)
c = 0;             % Dirichlet value on the outer boundary

cgTol = 1e-8;      % relative residual tolerance
maxIter = 3000;    % common iteration budget
useOmegaOpt = false; % false: reuse omegaByGeom; true: estimate the spectrum for each case
% Previously computed spectral optima for n = 1024, m = 256.
% The entries follow the row order of geoms above.
omegaByGeom = [ % Previously computed for n = 1024, hardly changes with smaller n
    0.790656387363933  % L-shape
    0.795290070048415  % Asymmetric T
    0.795832102800134  % T-shape
    0.785693314242318  % Rectangle
    0.78525562152532  % Two squares
    0.794733908648626  % Tall-stem T
    0.790321967235008  % Short-stem T
    0.785367266354203  % Wide T
];
substructuringCG = true; % substructuring: true solves its interface system by PCG
                         % without forming S (iterations in iters_Substructuring);
                         % false forms S and solves it directly
splitSetup = true; % estimate setup and per-iteration times with a one-step run
nRepeats = 2;     % fastest timed repetition and its matching solution
useParallel = true;
workerList = 2; % set to 2 for geometry-only comparisons
quickTest = false; % n = 8, 16; workers <= 4

saveCSV = true;       % write the results table to runName.csv after every method
makePlots = true;     % per-n summary: run time, error, residual, iterations and peak memory
maxDenseGB = 20;    % maximum estimated dense Schur complement and solve copy (GiB),
                    % checked only when substructuringCG is false (S formed)
memBudgetGB = 29;     % memory budget, drawn on the memory panel
visualize = true;     % plot each method's solution with visualizeMySolution
plotFormats = {'png','fig'};   % file types each figure is saved as
localRoot = '';       % local folder for each run's results; '' = 'DD results' in the current folder
resultsRoot = '';     % MATLAB Drive folder they are copied to; '' = 'DD results' in your MATLAB Drive

opts.type = 'ict';    % threshold incomplete Cholesky preconditioner
opts.droptol = 7e-5;  % tuned tolerance for Cartesian ordering
validateattributes(nRepeats,{'numeric'},{'scalar','integer','positive'});
validateattributes(omegaByGeom,{'numeric'},{'vector','real','finite','positive','<',1});
assert(numel(omegaByGeom)==size(geoms,1), ...
       'omegaByGeom must have one entry per row of geoms.');
validateattributes(workerList,{'numeric'},{'vector','integer','positive','finite'});
assert(numel(unique(workerList)) == numel(workerList), 'Worker counts must be unique.');
workerList = sort(workerList(:).');
assert(all(mod(overlap*nList,1)==0), 'overlap*n must be integral.');
if quickTest
    nList = [8 16];
    workerList = workerList(workerList <= 4);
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

%% Cores and compatibility checks
maxNumCompThreads('automatic');
allCompThreads = maxNumCompThreads;
usePool = useParallel && ~isempty(ver('parallel'));
if usePool
    tooMany = workerList > allCompThreads;
    if any(tooMany)
        fprintf('Skipping worker counts above %d cores: %s\n',allCompThreads,mat2str(workerList(tooMany)));
        workerList = workerList(~tooMany);
    end
else
    tooMany = workerList > allCompThreads;
    workerList = workerList(~tooMany);
    fprintf('No thread pool is requested by this driver; worker count denotes computational threads only.\n');
end
assert(~isempty(workerList),'No requested worker count is available.');
assert(exist('addSchwarzPCG','file') ~= 0,'addSchwarzPCG.m must be on the MATLAB path.');
fprintf('Requested workers: %s; all-core assembly/reference/eigs: %d.\n',mat2str(workerList),allCompThreads);
fprintf('useOmegaOpt = %d; splitSetup = %d.\n',useOmegaOpt,splitSetup);
fprintf('omegaByGeom (previous spectral optima at n=1024, m=256):\n');
for g = 1:size(geoms,1)
    fprintf('  %s: %.15g\n',geoms{g,1},omegaByGeom(g));
end
if ~useOmegaOpt
    fprintf('Reusing omegaByGeom; no eigenvalue computations will be performed.\n');
    if any(nList ~= 1024) || overlap ~= 0.25
        warning('omegaByGeom was computed for n=1024, m=256; values for other settings are approximate.');
    end
end
fprintf('IC-PCG: Cartesian ordering, ICT droptol = %g; reordering excluded from solver timings.\n',opts.droptol);

%% Initialize the study
[gIdx,nIdx] = ndgrid(1:size(geoms,1),1:numel(nList));
nCol = nList(nIdx);
cases = [gIdx(:),nCol(:)];
nCases = size(cases,1);
nTotal = nCases*numel(workerList);
domainCol = cell(nTotal,1);
methodTags = {'pcg','Substructuring','multSchwarz','addSchwarz','ASpcg'};
methodLabels = {'pcg (ichol)','Substructuring','Multiplicative Schwarz','Additive Schwarz','AS-pcg'};
colNames = [csvColumns(),scalabilityColumns(),residualColumns(),fixedProblemColumns(), ...
            substructuringColumns()];
col = cell2struct(num2cell(1:numel(colNames)),colNames,2);
res = nan(nTotal,numel(colNames));
results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,0);

%% Warm-up and memory measurement
[A0,b0,I10,I20,Gamma0,J10,J20] = Construct_Tshape(4,2,2,2,1,2,Construct_gaussSource(2,2,peak,width),c,1);
warm = {A0,b0,{I10,I20},Gamma0,{J10,J20}};
warmIC = warm;
[warmIC{1},warmIC{2}] = cartesianSystem(A0,b0,warm{3},Gamma0);
clear A0 b0 I10 I20 Gamma0 J10 J20
if useOmegaOpt
    try
        schwarzSpectrum(warm{1},warm{5});
    catch err
        fprintf('Spectrum warm-up failed: %s\n',err.message);
    end
end
memTracking = resetPeakMemory() && isfinite(peakMemoryGB());
if memTracking
    resetMem = @resetPeakMemory;
    memPeak = @peakMemoryGB;
else
    resetMem = @() false;
    memPeak = @() NaN;
end
fprintf('Times include setup; fastest of %d runs. Spectrum and split-time diagnostics are separate.\n',nRepeats);

%% Numerical experiments
t = 0;
skipped = [];
warmed = [];
for caseID = 1:nCases
    [name,x1,y1,x2,y2,a] = geoms{cases(caseID,1),:};
    n = cases(caseID,2);
    m = overlap*n;
    h = 1/n;
    omega = omegaByGeom(cases(caseID,1));
    fprintf('\nCase %d of %d: %s, n = %d, m = %d\n',caseID,nCases,name,n,m);
    maxNumCompThreads(allCompThreads);
    resetMem();
    try
        gridVals = [n*[x1,y1,x2,y2,a],m];
        assert(all(abs(gridVals-round(gridVals)) <= 1e-9),'Discretization parameters must be integers in grid units.');
        sourceFcn = makeSource(x1,y1,x2,a,peak,width,sourceOnInterface);
        tBuild = tic;
        [A,b,I1,I2,Gamma,J1,J2] = Construct_Tshape(x1,y1,x2,y2,a,n,sourceFcn,c,m);
        buildTime = toc(tBuild);
    catch err
        fprintf('Assembly failed: %s\n',err.message);
        failedMem = memPeak();
        for failedP = workerList
            if ismember(failedP,skipped), continue; end
            t = t + 1;
            domainCol{t} = name;
            res(t,[col.x1,col.y1,col.x2,col.y2,col.a,col.n,col.m,col.h,col.study]) = [x1,y1,x2,y2,a,n,m,h,1];
            res(t,[col.k,col.c,col.omega,col.workers,col.cgTol,col.mem_build]) = [2,c,omega,failedP,cgTol,failedMem];
            for failedJ = 1:numel(methodTags)
                res(t,col.(['status_' methodTags{failedJ}])) = -1;
            end
        end
        results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,t);
        copyToDrive(runDir,driveDir);
        clear A b I1 I2 Gamma J1 J2
        continue
    end
    buildMem = memPeak();
    N = size(A,1);
    Ik = {I1,I2}; Jk = {J1,J2};
    bNorm = norm(b,2);
    uRef = []; tRef = NaN;
    try
        tStart = tic; uRef = A\b; tRef = toc(tStart);
        assert(isreal(uRef) && numel(uRef)==N && all(isfinite(uRef(:))),'Invalid direct reference.');
        uRef = uRef(:);
    catch err
        uRef = [];
        fprintf('Reference failed: %s\n',err.message);
    end
    % Leave spectral diagnostics unavailable when reusing omega; eigs costs zero.
    spec = [NaN,NaN,NaN,0];
    if useOmegaOpt
        tEig = tic;
        try
            [lambdaMin,lambdaMax,eigFlag] = schwarzSpectrum(A,Jk);
            % With two overlapping subdomains the largest eigenvalue is 2.
            % Keep the computed value for comparison and require reliable eigs.
            spec = [lambdaMin,lambdaMax,2/(lambdaMin+lambdaMax),toc(tEig)];
            if eigFlag == 0 && isfinite(spec(3)) && spec(3)>0 && spec(3)<2/spec(2)
                omega = spec(3);
            else
                fprintf('Spectrum estimate did not pass checks; using omegaByGeom = %.15g.\n',omega);
            end
        catch err
            spec(4) = toc(tEig);
            fprintf('Spectrum estimate failed: %s. Using omegaByGeom = %.15g.\n',err.message,omega);
        end
    end
    if useOmegaOpt
        fprintf('N=%d, NC=%d, lambdaMin=%g, lambdaMax=%g, omegaOpt=%g, omega=%.15g, eigs time=%g s\n',N,numel(Gamma),spec(1),spec(2),spec(3),omega,spec(4));
    else
        fprintf('N=%d, NC=%d, omega=%.15g (reused), eigs time=0 s\n',N,numel(Gamma),omega);
    end
    plotted = false;
    for p = workerList
        if ismember(p,skipped), continue; end
        poolSize = 0;
        if usePool
            poolSize = useThreadPool(p);
            if poolSize ~= p
                fprintf('Skipping unavailable pool size %d.\n',p);
                skipped(end+1) = p; %#ok<SAGROW>
                continue
            end
        end
        maxNumCompThreads(p);
        % Warm up each new pool before timing, including a recreated pool.
        if usePool || ~ismember(p,warmed)
            for j = 1:numel(methodTags)
                try
                    if strcmp(methodTags{j},'pcg')
                        solveMethod(methodTags{j},warmIC{:},cgTol,maxIter,omega,opts,substructuringCG);
                    else
                        solveMethod(methodTags{j},warm{:},cgTol,maxIter,omega,opts,substructuringCG);
                    end
                catch err
                    fprintf('Warm-up for %s failed: %s\n',methodLabels{j},err.message);
                end
            end
            warmed = unique([warmed,p]);
        end
        t = t + 1;
        domainCol{t} = name;
        res(t,[col.x1,col.y1,col.x2,col.y2,col.a,col.n,col.m,col.h,col.study]) = [x1,y1,x2,y2,a,n,m,h,1];
        res(t,[col.N,col.NC,col.time_build,col.mem_build]) = [N,numel(Gamma),buildTime,buildMem];
        % nRows, nCols, xSub and ySub are inapplicable to unequal T subdomains.
        res(t,[col.k,col.c,col.omega,col.workers,col.poolWorkers,col.cgTol,col.bNorm]) = [2,c,omega,p,poolSize,cgTol,bNorm];
        res(t,[col.lambdaMin,col.lambdaMax,col.omegaOpt,col.time_eigs]) = spec;
        res(t,col.cg_Substructuring) = substructuringCG;
        resetMem();
        try
            [out,tDirect] = timeRuns(@() A\b,1,nRepeats);
            [~,rr,~,ar] = assessSolution(out{1},uRef,A,b,cgTol,0);
            res(t,[col.time_direct,col.relres_direct,col.absres_direct]) = [tDirect,rr,ar];
        catch err
            fprintf('Timed direct solve failed: %s\n',err.message);
        end
        clear out
        res(t,col.mem_direct) = memPeak();
        results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,t);
        for j = 1:numel(methodTags)
            tag = methodTags{j};
            fprintf('Running %s: %s, n=%d, workers=%d\n',methodLabels{j},name,n,p);
            if strcmp(tag,'Substructuring') && ~substructuringCG && 16*numel(Gamma)^2/2^30 > maxDenseGB
                fprintf('Substructuring skipped: dense Schur storage exceeds %g GiB.\n',maxDenseGB);
                continue
            end
            u = []; status = -1;
            maxNumCompThreads(p);
            resetMem();
            solveA = A; solveB = b; cartOrder = [];
            try
                if strcmp(tag,'pcg')
                    % Only IC-PCG uses the Cartesian system. Prepare it once
                    % for both the full solves and the one-step diagnostics.
                    tReorder = tic;
                    [solveA,solveB,cartOrder] = cartesianSystem(A,b,Ik,Gamma);
                    fprintf('  Cartesian reordering: %g s (excluded from time_pcg).\n',toc(tReorder));
                end
                [out,tRun] = timeRuns(@() solveMethod(tag,solveA,solveB,Ik,Gamma,Jk,cgTol,maxIter,omega,opts, ...
                                                      substructuringCG),3,nRepeats);
                [u,iter,flag] = out{:}; clear out
                if strcmp(tag,'pcg')
                    % Restore arrowhead ordering for residuals, errors and plots.
                    uOriginal = zeros(size(b));
                    uOriginal(cartOrder) = u;
                    u = uOriginal;
                    clear uOriginal
                end
                [relErr,relres,status,absres] = assessSolution(u,uRef,A,b,cgTol,flag);
                res(t,[col.(['err_' tag]),col.(['time_' tag]),col.(['relres_' tag]),col.(['status_' tag]),col.(['absres_' tag])]) = [relErr,tRun,relres,status,absres];
                if isfield(col,['iters_' tag]), res(t,col.(['iters_' tag])) = iter; end
                if isfield(col,['flag_' tag]), res(t,col.(['flag_' tag])) = flag; end
                fprintf('  time=%g s, iterations=%g, relres=%g, status=%d\n',tRun,iter,relres,status);
            catch err
                status = -1;
                res(t,col.(['status_' tag])) = -1;
                fprintf('%s failed: %s\n',methodLabels{j},err.message);
            end
            res(t,col.(['mem_' tag])) = memPeak();
            clear out
            % Save the full solve before the optional one-step timing diagnostic.
            results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,t);
            if splitSetup && isfield(col,['setup_' tag]) && isfinite(res(t,col.(['time_' tag])))
                res(t,[col.(['setup_' tag]),col.(['periter_' tag])]) = splitTime( ...
                    @() solveMethod(tag,solveA,solveB,Ik,Gamma,Jk,cgTol,1,omega,opts,substructuringCG),3,nRepeats, ...
                    res(t,col.(['time_' tag])),res(t,col.(['iters_' tag])));
            end
            clear solveA solveB cartOrder uOriginal
            results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,t);
            maxNumCompThreads(allCompThreads);
            % A compact stats entry is available even without solution figures.
            appendText(statsFile,sprintf('\n%s | n=%d | m=%d | p=%d | %s | omega=%g | time=%g | relerr=%g | relres=%g | absres=%g | status=%g\n', ...
                name,n,m,p,methodLabels{j},omega,res(t,col.(['time_' tag])),res(t,col.(['err_' tag])), ...
                res(t,col.(['relres_' tag])),res(t,col.(['absres_' tag])),res(t,col.(['status_' tag]))));
            if visualize && ~plotted && status ~= -1 && ~isempty(uRef)
                reference = struct('uDirect',uRef,'directSolveTime',tRef);
                fileName = sprintf('%s_n%04d_p%02d_%s',regexprep(lower(name),'[^a-z0-9]+','_'),n,p,tag);
                plotSolution(u,A,b,I1,I2,Gamma,J1,J2,x1,y1,x2,y2,a,n,m,c,sourceFcn, ...
                    reference,methodLabels{j},name,plotDir,fileName,plotFormats,statsFile);
                clear reference
            end
            clear u iter flag relErr relres absres
        end
        plotted = true;
        maxNumCompThreads(allCompThreads);
        if makePlots
            try
                saveSummary(results,geoms,n,p,methodTags,methodLabels,memBudgetGB,plotDir,plotFormats);
                if splitSetup, saveSetupSummary(results,geoms,n,p,methodTags,methodLabels,plotDir,plotFormats); end
            catch err
                fprintf('Summary plotting failed: %s\n',err.message);
            end
        end
        copyToDrive(runDir,driveDir);
    end
    clear A b I1 I2 Gamma J1 J2 Ik Jk uRef sourceFcn
end
results = checkpoint(csvFile,saveCSV,domainCol,res,colNames,t);
disp(results);
fprintf('\nTotal time: %.2f h. Results: %s\n',toc(tAll)/3600,runDir);
diary off
copyToDrive(runDir,driveDir);

%% Local functions
function saveSummary(results,geoms,n,p,tags,labels,memBudgetGB,folder,formats)
% One summary per n and p, redrawn after each worker row. Filled markers
% denote convergence, hollow markers nonconvergence. A\b is the reference
% only and is excluded from comparisons. Figures stay hidden and are closed.
    rows = results(results.n == n & results.workers == p,:);
    if isempty(rows), return; end
    domainNames = geoms(:,1)';
    [~,pos] = ismember(rows.domain,domainNames);
    lineColors = lines(6);           % A\b, then the five compared methods
    markers = {'o','s','^','d','p'};
    dodge = linspace(-0.24,0.24,numel(tags));
    metrics = {'time','err','relres','iters','absres'};
    yLabels = {'Time (s)','||u-u_{direct}||_2 / ||u_{direct}||_2', ...
               '||b-Au||_2 / ||b||_2','Iterations','||b-Au||_2'};
    titles = {'Run time','Relative error','True relative residual','Iterations','True absolute residual'};
    fig = figure('Visible','off','Position',[50,50,1800,850], ...
        'Name',sprintf('Geometry summary, n = %d',n));
    cleanup = onCleanup(@() closeIfValid(fig)); %#ok<NASGU>
    for q = 1:5
        ax = subplot(2,3,q,'Parent',fig);
        hold(ax,'on');
        methods = 1:numel(tags);
        if q == 4 && ~any(rows.iters_Substructuring > 0)
            methods = [1,3,4,5];                 % S formed and solved directly: no iterations
        end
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
        if q == 3, yline(ax,rows.cgTol(1),'--k','Tolerance','HandleVisibility','off'); end
        if q == 5
            thresholds = rows.cgTol .* rows.bNorm;
            plot(ax,pos,thresholds,'--k','HandleVisibility','off');
        end
        ylabel(ax,yLabels{q});
        title(ax,titles{q});
        legend(ax,hh,labels(methods),'Location','best');
        domainAxis(ax,domainNames);
    end

    % Peak memory of compared methods, with the memory budget
    ax = subplot(2,3,6,'Parent',fig);
    hold(ax,'on');
    memNames = strcat('mem_',tags);
    memMarkers = markers;
    memDodge = dodge;
    hh = gobjects(numel(memNames),1);
    for k = 1:numel(memNames)
        vals = rows.(memNames{k});
        vals(~isfinite(vals) | vals <= 0) = NaN;
        hh(k) = plot(ax,pos+memDodge(k),vals,memMarkers{k}, ...
            'LineStyle','none','Color',lineColors(k+1,:), ...
            'MarkerFaceColor',lineColors(k+1,:),'MarkerSize',7);
    end
    yline(ax,memBudgetGB,'--',sprintf('%g GB budget',memBudgetGB), ...
        'Color',[0.5 0.5 0.5],'LabelHorizontalAlignment','left');
    set(ax,'YScale','log');
    mem = [reshape(rows{:,memNames},[],1); memBudgetGB];
    mem = mem(isfinite(mem) & mem > 0);
    ylim(ax,[min(mem)/1.5,max(mem)*1.5]);      % keeps the budget line in view
    ylabel(ax,'Peak memory (GB)');
    title(ax,'Peak memory');
    legend(ax,hh,labels,'Location','best','Interpreter','none');
    domainAxis(ax,domainNames);

    sgtitle(fig,sprintf('Geometry study, n = %d (h = %.3g), p = %d',n,1/n,p));
    saveFigure(fig,folder,sprintf('summary_n%04d_p%02d',n,p),formats);
end

function saveSetupSummary(results,geoms,n,p,tags,labels,folder,formats)
    rows = results(results.n==n & results.workers==p,:);
    if isempty(rows), return; end
    names = geoms(:,1)';
    [~,pos] = ismember(rows.domain,names);
    fig = figure('Visible','off','Position',[50,50,1800,850]);
    cleanup = onCleanup(@() closeIfValid(fig)); %#ok<NASGU>
    which = [1,3,4,5];
    for i = 1:numel(which)
        j = which(i); tag = tags{j};
        ax = subplot(2,2,i,'Parent',fig);
        setupT = rows.(['setup_' tag]);
        solveT = rows.(['periter_' tag]).*rows.(['iters_' tag]);
        solveT(rows.(['iters_' tag])<=1 & isfinite(setupT)) = 0;
        bad = rows.(['status_' tag])~=1;
        setupT(bad)=NaN; solveT(bad)=NaN;
        vals = nan(numel(names),2);
        vals(pos,:) = [setupT,solveT];
        bar(ax,vals,'stacked');
        domainAxis(ax,names); ylabel(ax,'Time (s)'); title(ax,labels{j});
        legend(ax,{'Estimated setup','Estimated iteration time'},'Location','best');
    end
    sgtitle(fig,sprintf('Setup and iterations, n=%d, p=%d',n,p));
    saveFigure(fig,folder,sprintf('setup_iterations_n%04d_p%02d',n,p),formats);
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

function [u,iter,flag] = solveMethod(tag,A,b,Ik,Gamma,Jk,tol,maxIter,omega,opts,subCG)
% Runs one method, setup included. For substructuring, subCG chooses PCG on
% its interface system (iter = its iterations) or S formed and solved
% directly (iter = NaN). flag is pcg's flag, and 0 for the other methods.
    iter = NaN;
    flag = 0;
    switch tag
        case 'pcg'
            [u,iter,flag] = solveICCG(A,b,tol,maxIter,opts);
        case 'Substructuring'
            [u,subIter] = Substructuring(A,b,Ik,Gamma,subCG,tol,maxIter);
            if subCG
                iter = subIter;
            end
        case 'multSchwarz'
            [u,iter] = multSchwarz(A,b,Jk,tol,maxIter,zeros(size(b)));
        case 'addSchwarz'
            [u,iter] = addSchwarz(A,b,Jk,tol,maxIter,zeros(size(b)),omega);
        case 'ASpcg'
            [u,flag,~,iter] = addSchwarzPCG(A,b,Jk,tol,maxIter);
        otherwise
            error('Unknown method: %s',tag);
    end
end

function [Ac,bc,perm] = cartesianSystem(A,b,Ik,Gamma)
% Construct_Tshape numbers each interior row from left to right, first I1,
% then I2, then Gamma. In Cartesian order, the interface row lies between
% the lower and upper interiors, independently of the stem's offset.
% perm maps Cartesian indices to the original arrowhead indices.
    perm = [Ik{1}(:); Gamma(:); Ik{2}(:)];
    assert(numel(perm)==size(A,1) && numel(b)==size(A,1), ...
           'Invalid Cartesian permutation size.');
    Ac = A(perm,perm);
    bc = b(perm);
end

function [u,iter,flag] = solveICCG(A,b,tol,maxIter,opts)
% PCG on the already Cartesian-ordered system. The incomplete Cholesky
% factorization and its transpose are included in the measured solver time.
    L = ichol(A,opts);
    [u,flag,~,iter] = pcg(A,b,tol,maxIter,L,L',zeros(size(b)));   % zero initial guess
end

function sourceFcn = makeSource(x1,y1,x2,a,peak,width,onInterface)
    if onInterface
        sourceFcn = Construct_gaussSource(a+x2/2,y1,peak,width);
    else
        sourceFcn = Construct_gaussSource(x1/2,y1,peak,width);
    end
end

%% CSV schema shared with Benchmark_Workers_Subdomains.m

function names = csvColumns()
% The numeric columns of the results CSV, after the text column 'domain'
% (the geometry's name). Both drivers write exactly these columns, so their
% CSVs can be stacked:
%   x1, y1, x2, y2, a        the geometry, as passed to Construct_Tshape
%   n, m, h, study           the grid (h = 1/n), the Schwarz overlap in grid
%                            layers and its rule (1: m = overlap*n, 2: m = 2)
%   N, NC                    the numbers of unknowns and interface unknowns
%   time_build, mem_build    building the system with Construct_Tshape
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

function names = scalabilityColumns()
% The columns of Lap2DFixedWorkersScalingSubdomains's CSV after the shared
% ones of csvColumns (the same names, so the CSVs can be stacked):
%   k, nRows, nCols   the number of subdomains, in nRows rows and nCols
%                     columns
%   xSub, ySub        the size of each subdomain; the domain is
%                     (nCols*xSub) x (nRows*ySub)
%   c, omega          the Dirichlet value and the relaxation parameter
%                     additive Schwarz used (the case's omega_opt, or
%                     the reused geometry-specific value from omegaByGeom)
%   workers           the worker count: the thread workers and the
%                     computational threads every method had
%   poolWorkers       the size of the thread pool that ran (0: none, so the
%                     parfor loops ran on one core)
%   relres_direct     the true relative residual of A\b: about the smallest
%                     any method can reach
%   *_ASpcg           pcg preconditioned by additive Schwarz, as for pcg
    names = {'k', 'nRows', 'nCols', 'xSub', 'ySub', 'c', 'omega', 'workers', ...
             'poolWorkers', 'relres_direct', ...
             'err_ASpcg', 'time_ASpcg', 'iters_ASpcg', 'mem_ASpcg', ...
             'relres_ASpcg', 'status_ASpcg', 'flag_ASpcg'};
end

function names = residualColumns()
% Appended columns; all existing CSV column positions are preserved.
    tags = methodStyle();
    names = [{'cgTol', 'bNorm'}, strcat('absres_', tags)];
end

function names = fixedProblemColumns()
% This driver's own columns of the results CSV, after the shared, scalability
% and residual ones:
%   lambdaMin, lambdaMax  the extreme eigenvalues of P = B*A, the operator of
%                         additive Schwarz, for the case (from eigs)
%   omegaOpt              2/(lambdaMin + lambdaMax), the case's theoretical
%                         optimum omega (the column omega holds the one used)
%                         lambdaMin, lambdaMax and omegaOpt are NaN when
%                         reusing omegaByGeom instead of running eigs.
%   time_eigs             how long eigs took (once per case, on all cores;
%                         not part of additive Schwarz's run time); zero
%                         when reusing omegaByGeom
%   setup_*, periter_*    for pcg, both Schwarz methods and AS-pcg: the setup
%                         time and the time per iteration (see splitTime);
%                         the iterations took periter_* x iters_* in all
    iterTags = {'pcg', 'multSchwarz', 'addSchwarz', 'ASpcg'};
    names = [{'lambdaMin', 'lambdaMax', 'omegaOpt', 'time_eigs'}, ...
             strcat('setup_', iterTags), strcat('periter_', iterTags)];
end

function names = substructuringColumns()
% Appended after all the other columns, so their positions are preserved:
%   iters_Substructuring  substructuring's PCG iterations on the interface
%                         system (NaN when S is formed and solved directly)
%   cg_Substructuring     1 when that system was solved by PCG without
%                         forming S, 0 when S was formed and solved directly
%                         (the driver's substructuringCG setting)
    names = {'iters_Substructuring', 'cg_Substructuring'};
end

function [tags, labels, colors, markers] = methodStyle()
% The six methods in the order they run: the tags of their CSV columns,
% their labels, and the colour and marker each keeps in every plot (the
% first five as in Benchmark_Mesh's summary).
    tags    = {'direct', 'pcg', 'Substructuring', 'multSchwarz', 'addSchwarz', 'ASpcg'};
    labels  = {'A\b', 'pcg (ichol)', 'Substructuring', 'Multiplicative Schwarz', ...
               'Additive Schwarz', 'AS-pcg'};
    colors  = lines(6);
    markers = {'v', 'o', 's', '^', 'd', 'p'};
end

function times = splitTime(firstRun, nOut, nRepeats, tFull, iters)
% A method's run time tFull, over iters iterations, split into its setup and
% its time per iteration, times = [setup, perIter], with T1, the run time of
% firstRun (the method stopped after one iteration; the fastest of nRepeats
% runs): perIter = (tFull - T1)/(iters - 1) and setup = T1 - perIter, both
% at least 0. A method that needed one iteration can't be split: its setup is
% tFull and perIter is NaN. The stopped run's warnings (not converged) are
% kept out of the console and the log.
    times = [NaN, NaN];
    warnState = warning('off', 'all');
    try
        [~, t1] = timeRuns(firstRun, nOut, nRepeats);
    catch
        t1 = NaN;
    end
    warning(warnState);
    if ~isfinite(t1) || ~isfinite(iters)
        return
    end
    if iters > 1
        perIter = max(0, (tFull - t1)/(iters - 1));
        times = [max(0, t1 - perIter), perIter];
    else
        times = [tFull, NaN];
    end
end

function [lambdaMin, lambdaMax, flag] = schwarzSpectrum(A, Jk)
% The smallest and largest eigenvalues of P = B*A, the operator one sweep of
% additive Schwarz applies, where B = sum_k R_k'*inv(A(Jk{k},Jk{k}))*R_k is
% the correction addSchwarz.m computes (same subdomains, same Cholesky
% factorizations). P is self-adjoint in the A-inner product, so its
% eigenvalues are real and positive. eigs finds each end of the spectrum with
% Krylov iterations; each iteration applies P once (a product with A and one
% solve per subdomain). The transposed factors are formed once here, rather
% than by L{k}'\ in every application. With one subdomain P = I, so both
% are 1. flag is 0 when both eigenvalues reached eigs's tolerance.
    N = size(A, 1);
    K = numel(Jk);
    if K == 1
        lambdaMin = 1;
        lambdaMax = 1;
        flag = 0;
        return
    end
    L = cell(1, K);
    U = cell(1, K);
    p = cell(1, K);
    for k = 1:K
        [L{k}, fail, p{k}] = chol(A(Jk{k}, Jk{k}), 'lower', 'vector');
        if fail ~= 0
            error('A(Jk{%d}, Jk{%d}) is not positive definite', k, k);
        end
        U{k} = L{k}';
    end
    applyP = @(x) applyB(A*x, Jk, L, U, p);
    oldRng = rng;          % a fixed start vector, so runs are repeatable,
    rng(0);                % without changing the caller's random numbers
    v0 = randn(N, 1);
    rng(oldRng);
    opts = {'IsFunctionSymmetric', false, 'Tolerance', 1e-8, 'MaxIterations', 500, ...
            'SubspaceDimension', min(30, N - 1), 'StartVector', v0, 'FailureTreatment', 'keep'};
    [~, dMax, flagMax] = eigs(applyP, N, 1, 'largestreal', opts{:});
    [~, dMin, flagMin] = eigs(applyP, N, 1, 'smallestreal', opts{:});
    lambdaMax = real(dMax);
    lambdaMin = real(dMin);
    flag = max(flagMax, flagMin);
    if ~(isfinite(lambdaMin) && isfinite(lambdaMax) && 0 < lambdaMin && lambdaMin <= lambdaMax)
        error('eigs returned lambdaMin = %g, lambdaMax = %g', lambdaMin, lambdaMax);
    end
end

function y = applyB(r, Jk, L, U, p)
% y = B*r: the sum over the subdomains of the local solves
% A(Jk{k},Jk{k}) \ r(Jk{k}), with the Cholesky factors L{k}, U{k} = L{k}'
% and their permutation vectors p{k}, as in addSchwarz.m
    y = zeros(size(r));
    for k = 1:numel(Jk)
        rk = r(Jk{k});
        z = U{k} \ (L{k} \ rk(p{k}));
        dk = zeros(size(rk));
        dk(p{k}) = z;
        y(Jk{k}) = y(Jk{k}) + dk;
    end
end

function nWorkers = useThreadPool(p)
% Makes the parallel pool a thread pool of exactly p workers, shutting any
% other pool down first, and returns its size (0 if none could be started).
% What parpool and delete print is kept out of the console and the log.
    nWorkers = 0;
    try
        pool = gcp('nocreate');
        if ~isempty(pool) && ~(isa(pool, 'parallel.ThreadPool') && pool.NumWorkers == p)
            evalc('delete(pool)');
            pool = [];
        end
        if isempty(pool)
            evalc('pool = parpool(''Threads'', p);');   % the size argument needs R2022b or later
        end
        nWorkers = pool.NumWorkers;
    catch err
        fprintf('   Could not start a thread pool of %d workers: %s\n', p, err.message);
    end
end

function [relErr, relres, status, absres] = assessSolution(u, uRef, A, b, tol, flag)
% How good a solution u of A*u = b is:
%   relErr = ||u - uRef||_2 / ||uRef||_2, the error relative to the direct
%            solve uRef (NaN without one),
%   relres = ||b - A*u||_2 / ||b||_2, the true relative residual (absolute
%            when b = 0),
%   absres = ||b - A*u||_2, the true absolute residual,
%   status = 1 converged (relres <= tol, and flag == 0, where flag is
%            pcg's flag and 0 for the other methods), 0 not converged,
%            -1 not a finite real vector of the right size (relErr and
%            relres are then NaN).
    relErr = NaN;
    relres = NaN;
    absres = NaN;
    status = -1;
    if ~(isnumeric(u) && isreal(u) && numel(u) == numel(b) && all(isfinite(u(:))))
        return
    end
    u = u(:);
    bNorm = norm(b, 2);
    if bNorm == 0
        bNorm = 1;
    end
    absres = norm(b - A*u, 2);
    relres = absres / bNorm;
    status = double(relres <= tol && flag == 0);
    if ~isempty(uRef)
        relErr = norm(u - uRef, 2) / norm(uRef, 2);
    end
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
% Adds txt to the end of the file; a failed write is reported but doesn't stop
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
                error('%s', msg);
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