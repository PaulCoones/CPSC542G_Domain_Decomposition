%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%    AI ACKNOWLEDGEMENT     %%%
%%%    ------------------     %%%
%%%  CREATED IN PART THROUGH  %%%
%%%    THE COMBINED USE OF    %%%
%%%    CLAUDE AND CHATGPT     %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Benchmark_Overlap.m
% Driver script: how multiplicative and additive Schwarz, and pcg
% preconditioned by additive Schwarz (AS-pcg, with addSchwarzPCG), depend on
% the overlap m (in grid layers) on the T-shaped domain of Benchmark_Mesh,
% with the grid fixed at n = 1024. The T-shape, source, Dirichlet value,
% tolerance, iteration limit and relaxation parameter are those of
% Benchmark_Mesh. pcg (with an incomplete Cholesky preconditioner) and
% substructuring (by default its interface system solved by PCG, S never
% formed; substructuringCG = false forms S and solves it directly) don't
% use the overlap, so they and the reference A\b run once, on the first
% case, and their results are copied into every row.
% The cases run from the largest m to the smallest: the Schwarz methods
% need the most iterations at small m, so the slowest cases come last, as
% the largest n do in the other drivers, and an interrupted run keeps the
% faster cases it finished.
% The timing, thread limits, peak-memory measurement, output folders,
% figure handling and CSV columns are the same as in Benchmark_Mesh and
% Lap2DFixedWorkersScalingSubdomains, so the CSVs can be stacked (their
% first columns are Benchmark_Geometry's). This driver's rows have
% study = 3 (n fixed, m varied); its rows with m = 2 and m = n/4 repeat
% Benchmark_Mesh's studies 2 and 1 at the same n. The functions at the end of
% the file that judge, record, save and plot the results, and the summary
% plots' handling of runs that didn't converge, are the same as in
% Lap2DFixedWorkersScalingSubdomains.
% Everything is saved as soon as each case is done, before the next one
% starts, so an interrupted run keeps what it finished: the CSV (one row
% per case so far), the two summary plots (redrawn each time) and the
% solution plots from visualizeMySolution (both Schwarz methods and AS-pcg
% for every m; pcg and substructuring once, drawn with the subdomains
% without overlap), which is handed the A\b solution so it doesn't solve
% the system again.
% Each run gets its own folder, named by runName (with the date and time,
% to the minute, added unless addTimestamp is false), holding runName.csv,
% the plots in runName_plots, a log of everything printed (including the
% tables) in runName_log.txt and what visualizeMySolution prints for each
% solution plot (the errors against A\b in several norms, residuals and
% subdomain sizes) in runName_solution_stats.txt. It is written locally
% ('DD results' in the current folder, by default), and after every case
% its new and changed files are copied to the same folder in your MATLAB
% Drive. Without MATLAB Drive only the local copy is kept.
% No figure window ever opens: every figure is drawn hidden, saved (.png
% and .fig; the .fig files open visible) and closed.
% pcg, substructuring, both Schwarz methods and AS-pcg run on nThreads
% computational threads, with nThreads pool workers for the parfor loops, so
% each gets the same cores; building the system, A\b and the plots use all
% of them.
% Every iterative method starts from a zero initial guess.
%
% For each overlap m it reports (in the CSV):
%   the geometry (domain, x1, y1, x2, y2, a), n (h = 1/n), m, the study (3),
%   the number of unknowns N and the number of interface unknowns NC,
%   the time and peak memory of building the system and the overlapping
%   subdomains for that m with Construct_Tshape (part of no method's run time),
%   for each Schwarz method and AS-pcg: the error relative to the direct
%   solve, err = ||u - A\b|| / ||A\b||, the run time (setup included; the
%   fastest of nRepeats runs), the iterations, the peak memory, the true
%   relative residual ||b - A*u|| / ||b||, the true absolute residual
%   ||b - A*u|| and a status (1 converged, 0 not converged, -1 failed), and
%   AS-pcg's flag,
%   and the same for A\b, pcg and substructuring, computed once,
%   then the columns Lap2DFixedWorkersScalingSubdomains adds (k = 2; nRows,
%   nCols, xSub and ySub, which describe its rectangular layouts, stay
%   empty; c, omega, the threads, the tolerance and ||b||).
% The console and the log also show the overlap width 2(m + 1)h, the
% distance between the two artificial boundaries, and the subdomain sizes.
% The summary plots, against m:
%   summary_overlap      the iterations of pcg, substructuring's PCG (when
%                        substructuringCG is true), both Schwarz methods and
%                        AS-pcg, and the run time, error against A\b and
%                        peak memory of those (pcg's and substructuring's
%                        are flat lines: they ran once)
%   summary_residuals    their true relative residual, with cgTol, and true
%                        absolute residual, with its equivalent cgTol*||b||
% A\b, the reference, is left out of both. As in
% Lap2DFixedWorkersScalingSubdomains, a converged run is a filled marker on
% a solid line, and a run that didn't converge or failed is a red cross,
% joined to its neighbours by a dashed line.
%
% Requires on the MATLAB path:
%   Construct_Tshape.m          [A, b, I1, I2, Gamma, J1, J2] = ...
%                              Construct_Tshape(x1, y1, x2, y2, a, n, sourceFcn, c, m)
%   Substructuring.m       [u, iters] = Substructuring(A, b, Ik, Gamma, enableCG, ...
%                                                  tol, maxit)
%   multSchwarz.m          [u, iters] = multSchwarz(A, b, Jk, tol, maxSweeps, uInit)
%   addSchwarz.m           [u, iters] = addSchwarz(A, b, Jk, tol, maxSweeps, uInit, omega)
%   addSchwarzPCG.m        [x, flag, relres, iter] = addSchwarzPCG(A, b, Jk, tol, maxIters)
%   Construct_gaussSource.m          sourceFcn = Construct_gaussSource(xo, yo, peak, width)
%   visualizeMySolution.m  the six-panel plot of one solution of a Construct_Tshape system

clear; clc;

%% Settings
runName      = 'final_overlap';     % names this run's folder and files,
                                    % e.g. 'Nov_29_Overnight_Overlap_Test'
addTimestamp = true;       % add the date and time (to the minute) to the folder name, so no
                           % run overwrites another; false: a folder of the same name is
                           % reused, its CSV and plots are overwritten and its logs are added to

n     = 1024;              % the grid is fixed: h = 1/n
mList = [2 4 8 16 32 64 128 256 341 512 683 768 922];   % the overlaps tested, in grid layers

% The T-shape, source and Dirichlet value of Benchmark_Mesh
domainName = 'T-shape';    % this geometry's name in the CSV's domain column
x1 = 4;
y1 = 2;
x2 = 2;
y2 = 2;
a = 1;

peak = 1;
width = 1;
sourceFcn    = Construct_gaussSource(x1/2, y1, peak, width);   % the middle of the interface, (2, 2)
c            = 0;          % Dirichlet value on the outer boundary
cgTol        = 1e-8;      % tolerance for pcg and the Schwarz iterations
maxIter      = 3000;       % iteration limit for pcg and both Schwarz methods: a safety stop
                           % above what any of them needs (additive Schwarz with m = 2
                           % needs about 4,500 at n = 1024)
omega        = 0.5;        % relaxation parameter for additive Schwarz
substructuringCG = true;   % substructuring: true solves its interface system by PCG without
                           % forming S (its iterations go in iters_Substructuring); false
                           % forms S and solves it directly
nRepeats     = 3;          % timed runs per method; the fastest is kept
useParallel  = true;       % run the parfor loops on a thread pool (Parallel Computing Toolbox)
nThreads     = 2;          % thread workers in that pool (one per subdomain), and the
                           % computational threads of pcg, substructuring and both
                           % Schwarz methods; A\b gets all of them
quickTest    = false;      % true: a quick check at n = 64, with the m values up to n/4
saveCSV      = true;       % write the results table to runName.csv after every case
makePlots    = true;       % plot iterations, run time, error and peak memory against m
memBudgetGB  = 29;         % memory budget, drawn on the memory plot
visualize    = true;       % plot the solutions with visualizeMySolution
plotFormats  = {'png', 'fig'};   % file types each figure is saved as
localRoot    = '';         % local folder for each run's results; '' = 'DD results' in the current folder
resultsRoot  = '';         % MATLAB Drive folder they are copied to; '' = 'DD results' in your MATLAB Drive

if quickTest
    n = 64;
    mList = mList(mList <= n/4);
end
% The largest m first: the Schwarz methods need the most iterations at small
% m, so the slowest cases come last
cases = sort(mList(:), 'descend');

%% Output folders: one per run, written locally and copied to MATLAB Drive
% Every file is written to the local folder first, so the results are kept
% even if MATLAB Drive is unavailable; after every case the new and changed
% files are copied to the MATLAB Drive folder.
if isempty(localRoot)
    localRoot = fullfile(pwd, 'DD results');
end
if isempty(resultsRoot)
    try
        resultsRoot = fullfile(matlabdrive, 'DD results');   % needs MATLAB Connector running
    catch
        warning(['MATLAB Drive not found (install and start MATLAB Connector); ' ...
                 'keeping only the local copy.']);
    end
end
assert(~isempty(runName) && ~any(ismember(runName, '/\:*?"<>|')), ...
       'runName must be a valid file name (no / \ : * ? " < > |).');
runFolder = runName;
if addTimestamp
    runFolder = [runName '_' char(datetime('now', 'Format', 'yyyy-MM-dd_HHmm'))];
end
runDir    = fullfile(localRoot, runFolder);     % every file is written here
driveDir  = '';                                 % and copied here
if ~isempty(resultsRoot) && ~strcmp(fullfile(resultsRoot), fullfile(localRoot))
    driveDir = fullfile(resultsRoot, runFolder);
end
if ~isfolder(runDir)
    mkdir(runDir);
end
if ~isempty(driveDir) && ~isfolder(driveDir)
    [ok, msg] = mkdir(driveDir);
    if ~ok
        warning('Could not create %s (%s); keeping only the local copy.', driveDir, msg);
        driveDir = '';
    end
end
csvFile = fullfile(runDir, [runName '.csv']);
plotDir = fullfile(runDir, [runName '_plots']);
logFile = fullfile(runDir, [runName '_log.txt']);
statsFile = fullfile(runDir, [runName '_solution_stats.txt']);
if (makePlots || visualize) && ~isfolder(plotDir)
    mkdir(plotDir);
end

diary off
diary(logFile);                     % record everything printed, including the tables
fprintf('Results for this run go to %s\n', runDir);
if ~isempty(driveDir)
    fprintf('and are copied after every case to %s\n', driveDir);
end
tAll = tic;

%% Parallel pool (started before any timing, so start-up isn't measured)
% A thread pool with exactly nThreads workers. Any other pool that is already
% open (process-based, or a different size) is shut down and replaced.
nWorkers = 0;
if useParallel && ~isempty(ver('parallel'))
    try
        pool = gcp('nocreate');
        if ~isempty(pool) && ~(isa(pool, 'parallel.ThreadPool') && pool.NumWorkers == nThreads)
            delete(pool);                              % wrong kind of pool, or wrong size
            pool = [];
        end
        if isempty(pool)
            pool = parpool('Threads', nThreads);       % the size argument needs R2022b or later
        end
        nWorkers = pool.NumWorkers;
    catch err
        warning('Benchmark_Overlap:noPool', 'Could not start a thread pool: %s', err.message);
    end
end
maxNumCompThreads('automatic');     % all cores, undoing any limit left from an earlier run
allCompThreads = maxNumCompThreads;  % for building the systems, A\b and the plots
fprintf(['Thread workers: %d (0 means no pool). Computational threads: %d for building the ' ...
         'systems, A\\b and the plots; %d for pcg, substructuring, both Schwarz methods and ' ...
         'AS-pcg\n'], ...
        nWorkers, allCompThreads, nThreads);

%% Warm-up: the first call of each code path is slower (compilation, worker set-up)
[A0, b0, I10, I20, Gamma0, J10, J20] = Construct_Tshape(4, 2, 2, 2, 1, 2, sourceFcn, c, 1);
x0 = A0 \ b0; %#ok<NASGU>
[~, ~] = icholPcg(A0, b0, cgTol, maxIter);
Substructuring(A0, b0, {I10, I20}, Gamma0, substructuringCG, cgTol, maxIter);
multSchwarz(A0, b0, {J10, J20}, cgTol, maxIter, zeros(size(b0)));
addSchwarz(A0, b0, {J10, J20}, cgTol, maxIter, zeros(size(b0)), omega);
[~, ~] = addSchwarzPCG(A0, b0, {J10, J20}, cgTol, maxIter);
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

%% Run the study
nCases    = numel(cases);
domainCol = repmat({domainName}, nCases, 1);   % the CSV's 'domain' column
% The same columns as Benchmark_Mesh's and Lap2DFixedWorkersScalingSubdomains'
% CSVs: Benchmark_Geometry's (see csvColumns), after the text column
% 'domain', then scalabilityColumns and residualColumns, so the CSVs can be
% stacked
colNames = [csvColumns(), scalabilityColumns(), residualColumns(), substructuringColumns()];
col = cell2struct(num2cell(1:numel(colNames)), colNames, 2);   % col.time_pcg = that column's index
res = nan(nCases, numel(colNames));
memCols = [col.mem_build, col.mem_direct, col.mem_pcg, col.mem_Substructuring, ...
           col.mem_multSchwarz, col.mem_addSchwarz, col.mem_ASpcg];
% The columns of the methods that don't use the overlap (A\b, pcg and
% substructuring): computed on the first case and copied into every row
baseCols = [col.time_direct, col.mem_direct, col.relres_direct, col.absres_direct, ...
            col.err_pcg, col.time_pcg, col.iters_pcg, col.mem_pcg, ...
            col.relres_pcg, col.status_pcg, col.flag_pcg, col.absres_pcg, ...
            col.err_Substructuring, col.time_Substructuring, col.mem_Substructuring, ...
            col.relres_Substructuring, col.status_Substructuring, col.absres_Substructuring, ...
            col.iters_Substructuring];

methodTags   = {'Substructuring', 'multSchwarz', 'addSchwarz', 'ASpcg'};   % as in colNames
methodLabels = {'Substructuring', 'Multiplicative Schwarz', 'Additive Schwarz', 'AS-pcg'};

% The summary figures, redrawn and saved after every case; never shown
if makePlots
    sumName = sprintf('T-shape overlap study, n = %d', n);
    figSum  = hiddenFigure('Name', sumName, 'Position', [50, 50, 1500, 950]);
    resName = sprintf('T-shape overlap study, n = %d: residuals', n);
    figRes  = hiddenFigure('Name', resName, 'Position', [50, 50, 1450, 600]);
end

% Console table: one row per overlap, for the two Schwarz methods and AS-pcg
% (A\b, pcg and substructuring don't use the overlap and are printed once,
% above it). Each heading is centred over its column, and the rows use the
% same widths.
ctr    = @(s, w) [blanks(floor((w - numel(s))/2)), s, blanks(ceil((w - numel(s))/2))];
rowFmt = ['%5d %7.4f %9d %9d | %6d %9.1e %9.2f | %6d %9.1e %9.2f | %6d %9.1e %9.2f | ' ...
          '%6.1f | %5s\n'];
hdr1 = [blanks(33) ' | ' ctr('Mult. Schwarz', 26) ' | ' ctr('Add. Schwarz', 26) ' | ' ...
        ctr('AS-pcg', 26) ' | ' ctr('peak', 6)];
hdr2 = [ctr('m', 5) ' ' ctr('width', 7) ' ' ctr('|J1|', 9) ' ' ctr('|J2|', 9) ...
        repmat([' | ' ctr('iters', 6) ' ' ctr('err', 9) ' ' ctr('time', 9)], 1, 3) ...
        ' | ' ctr('GB', 6) ' | ' ctr('done', 5)];
tableHead = sprintf('%s\n%s\n%s\n', hdr1, hdr2, repmat('-', 1, numel(hdr2)));
fprintf(['\nn = %d (h = %.3g); width = 2(m + 1)h, the distance between the two artificial ' ...
         'boundaries; |J1|, |J2| = the subdomain sizes\nerr = ||u - A\\b|| / ||A\\b||; ' ...
         'times in seconds (setup included), fastest of %d runs; peak = the most memory ' ...
         'MATLAB used in the case\n(the peak of each step, and each method''s residual and ' ...
         'status, are in the CSV); done = the clock time each row finished; started at %s\n\n'], ...
        n, 1/n, nRepeats, char(datetime('now', 'Format', 'HH:mm')));

haveBaseline  = false;   % A\b, pcg and substructuring: run on the first case that builds
headerPrinted = false;
uRef = [];               % the A\b solution, the reference for every error (the same for every m)
h = 1/n;
for t = 1:nCases
    m = cases(t);
    notes = {};
    built = false;
    sol = cell(1, 3);               % the Schwarz and AS-pcg solutions, for the plots
    basePlots = cell(0, 3);         % {solution, tag, label} of pcg and substructuring, once
    nJ = [NaN, NaN];                % the sizes of the two overlapping subdomains
    % study 3: n fixed, m varied
    res(t, [col.x1, col.y1, col.x2, col.y2, col.a, col.n, col.m, col.h, col.study]) = ...
        [x1, y1, x2, y2, a, n, m, h, 3];
    % The columns shared with Lap2DFixedWorkersScalingSubdomains: two
    % subdomains (nRows, nCols, xSub and ySub describe its rectangular
    % layouts, so they stay empty here), c, omega, the threads and the
    % tolerance
    res(t, [col.k, col.c, col.omega, col.workers, col.poolWorkers, col.cgTol, ...
            col.cg_Substructuring]) = [2, c, omega, nThreads, nWorkers, cgTol, ...
                                       substructuringCG];

    % Build the system and this m's overlapping subdomains
    resetMem();
    tBuild = tic;
    try
        [A, b, I1, I2, Gamma, J1, J2] = Construct_Tshape(x1, y1, x2, y2, a, ...
                                        n, sourceFcn, c, m);
        built = true;
        res(t, col.time_build) = toc(tBuild);
    catch err
        notes{end + 1} = sprintf('Construct_Tshape failed: %s', err.message);
    end
    res(t, col.mem_build) = memPeak();

    if built
        res(t, [col.N, col.NC, col.bNorm]) = [size(A, 1), numel(Gamma), norm(b, 2)];
        nJ = [numel(J1), numel(J2)];

        if haveBaseline
            res(t, baseCols) = baseline;    % A\b, pcg and substructuring don't use the overlap
        else
            % Reference: a direct solve of the whole system; every error is against it
            resetMem();
            try
                [out, tDirect] = timeRuns(@() A \ b, 1, nRepeats);
                uRef = out{1};
                [~, relRes, ~, absRes] = assessSolution(uRef, [], A, b, cgTol, 0);
                res(t, [col.time_direct, col.relres_direct, col.absres_direct]) = ...
                    [tDirect, relRes, absRes];
                if relRes > cgTol
                    notes{end + 1} = sprintf(['A\\b''s own relative residual, %.1e, is ' ...
                                              'above the tolerance (round-off)'], relRes);
                end
            catch err
                notes{end + 1} = sprintf('A\\b failed, so there are no errors: %s', err.message);
            end
            res(t, col.mem_direct) = memPeak();
            clear out

            % pcg and substructuring run on nThreads computational threads
            maxNumCompThreads(nThreads);

            % pcg on the whole system. Its incomplete Cholesky preconditioner
            % is built inside the timed call, so its cost counts, and it is
            % freed when the call returns.
            resetMem();
            try
                [out, tPcg] = timeRuns(@() icholPcg(A, b, cgTol, maxIter), 4, nRepeats);
                [relErr, relRes, status, absRes] = assessSolution(out{1}, uRef, A, b, cgTol, out{2});
                res(t, [col.err_pcg, col.time_pcg, col.iters_pcg, col.relres_pcg, ...
                        col.status_pcg, col.flag_pcg, col.absres_pcg]) = ...
                    [relErr, tPcg, out{4}, relRes, status, out{2}, absRes];
                if out{2} ~= 0
                    notes{end + 1} = sprintf('pcg stopped with flag %d after %d iterations', ...
                                             out{2}, out{4});
                elseif status ~= 1
                    notes{end + 1} = sprintf(['pcg did not pass the convergence checks: ' ...
                                              'relative residual %.1e'], relRes);
                end
                if status ~= -1
                    basePlots(end + 1, :) = {out{1}, 'pcg', 'pcg (ichol)'};
                end
            catch err
                res(t, col.status_pcg) = -1;
                notes{end + 1} = sprintf('pcg failed: %s', err.message);
            end
            clear out
            res(t, col.mem_pcg) = memPeak();

            % Substructuring: PCG on the interface system (S never formed), or S
            % formed and solved directly when substructuringCG is false
            resetMem();
            try
                [out, tRun] = timeRuns(@() Substructuring(A, b, {I1, I2}, Gamma, ...
                                           substructuringCG, cgTol, maxIter), 2, nRepeats);
                [relErr, relRes, status, absRes] = assessSolution(out{1}, uRef, A, b, cgTol, 0);
                res(t, [col.err_Substructuring, col.time_Substructuring, ...
                        col.relres_Substructuring, col.status_Substructuring, ...
                        col.absres_Substructuring]) = [relErr, tRun, relRes, status, absRes];
                if substructuringCG
                    res(t, col.iters_Substructuring) = out{2};   % its PCG iterations
                end
                if status ~= 1
                    notes{end + 1} = sprintf(['Substructuring did not pass the convergence ' ...
                                              'checks: relative residual %.1e'], relRes);
                end
                if status ~= -1
                    basePlots(end + 1, :) = {out{1}, 'Substructuring', 'Substructuring'};
                end
            catch err
                res(t, col.status_Substructuring) = -1;
                notes{end + 1} = sprintf('Substructuring failed: %s', err.message);
            end
            res(t, col.mem_Substructuring) = memPeak();
            clear out
            maxNumCompThreads(allCompThreads);

            baseline = res(t, baseCols);
            haveBaseline = true;
            subSolve = 'S formed and solved directly';
            if substructuringCG
                subSolve = sprintf('%d PCG iterations', res(t, col.iters_Substructuring));
            end
            fprintf(['Computed once, as A\\b, pcg and substructuring don''t use the overlap ' ...
                     '(N = %d, NC = %d):\n   A\\b %.2f s; pcg: err %.1e, %.2f s, %d ' ...
                     'iterations; substructuring: err %.1e, %.2f s, %s\n'], ...
                    size(A, 1), numel(Gamma), ...
                    res(t, [col.time_direct, col.err_pcg, col.time_pcg, col.iters_pcg, ...
                            col.err_Substructuring, col.time_Substructuring]), subSolve);
            if ~isempty(notes)
                fprintf('   %s\n', notes{:});
                notes = {};
            end
            fprintf('\n');
        end

        % Multiplicative and additive Schwarz on this m's overlapping
        % subdomains, on nThreads computational threads
        maxNumCompThreads(nThreads);
        Jk = {J1, J2};
        schwarz = {@() multSchwarz(A, b, Jk, cgTol, maxIter, zeros(size(b))), ...
                   @() addSchwarz(A, b, Jk, cgTol, maxIter, zeros(size(b)), omega)};
        for k = 1:2
            tag = methodTags{k + 1};
            resetMem();
            try
                [out, tRun] = timeRuns(schwarz{k}, 2, nRepeats);
                [relErr, relRes, status, absRes] = assessSolution(out{1}, uRef, A, b, cgTol, 0);
                res(t, [col.(['err_' tag]), col.(['time_' tag]), col.(['iters_' tag]), ...
                        col.(['relres_' tag]), col.(['status_' tag]), col.(['absres_' tag])]) = ...
                    [relErr, tRun, out{2}, relRes, status, absRes];
                if status ~= 1
                    notes{end + 1} = sprintf(['%s did not reach the tolerance: relative ' ...
                                              'residual %.1e after %d iterations'], ...
                                             methodLabels{k + 1}, relRes, out{2}); %#ok<SAGROW>
                end
                if status ~= -1
                    sol{k} = out{1};
                end
            catch err
                res(t, col.(['status_' tag])) = -1;
                notes{end + 1} = sprintf('%s failed: %s', methodLabels{k + 1}, err.message); %#ok<SAGROW>
            end
            res(t, col.(['mem_' tag])) = memPeak();
            clear out
        end
        clear schwarz

        % pcg preconditioned by additive Schwarz on the same overlapping
        % subdomains (addSchwarzPCG), so it too depends on m. Its subdomain
        % factorizations happen inside the timed call, so their cost counts.
        resetMem();
        try
            [out, tRun] = timeRuns(@() addSchwarzPCG(A, b, Jk, cgTol, maxIter), 4, nRepeats);
            [relErr, relRes, status, absRes] = assessSolution(out{1}, uRef, A, b, cgTol, out{2});
            res(t, [col.err_ASpcg, col.time_ASpcg, col.iters_ASpcg, col.relres_ASpcg, ...
                    col.status_ASpcg, col.flag_ASpcg, col.absres_ASpcg]) = ...
                [relErr, tRun, out{4}, relRes, status, out{2}, absRes];
            if out{2} ~= 0
                notes{end + 1} = sprintf('AS-pcg stopped with flag %d after %d iterations', ...
                                         out{2}, out{4});
            elseif status ~= 1
                notes{end + 1} = sprintf(['AS-pcg did not pass the convergence checks: ' ...
                                          'relative residual %.1e'], relRes);
            end
            if status ~= -1
                sol{3} = out{1};
            end
        catch err
            res(t, col.status_ASpcg) = -1;
            notes{end + 1} = sprintf('AS-pcg failed: %s', err.message);
        end
        res(t, col.mem_ASpcg) = memPeak();
        clear out Jk
        maxNumCompThreads(allCompThreads);   % all cores again, for the plots and the next case
    end

    if ~headerPrinted
        fprintf('%s', tableHead);
        headerPrinted = true;
    end
    fprintf(rowFmt, m, 2*(m + 1)*h, nJ, ...
            res(t, [col.iters_multSchwarz, col.err_multSchwarz, col.time_multSchwarz, ...
                    col.iters_addSchwarz, col.err_addSchwarz, col.time_addSchwarz, ...
                    col.iters_ASpcg, col.err_ASpcg, col.time_ASpcg]), ...
            max(res(t, memCols)), char(datetime('now', 'Format', 'HH:mm')));
    if ~isempty(notes)
        fprintf('   %s\n', notes{:});
    end

    % Save the results so far before going on to the next case. A failed
    % save is reported but doesn't stop the run.
    results = checkpoint(csvFile, saveCSV, domainCol, res, colNames, t);
    if makePlots
        try
            if ~isgraphics(figSum)      % recreate it if it was closed
                figSum = hiddenFigure('Name', sumName, 'Position', [50, 50, 1500, 950]);
            end
            drawOverlapSummary(figSum, results, memBudgetGB);
            saveFigure(figSum, plotDir, 'summary_overlap', plotFormats);
        catch err
            fprintf('   Could not save the summary plot: %s\n', err.message);
        end
        try
            if ~isgraphics(figRes)      % recreate it if it was closed
                figRes = hiddenFigure('Name', resName, 'Position', [50, 50, 1450, 600]);
            end
            drawResidualSummary(figRes, results, cgTol);
            saveFigure(figRes, plotDir, 'summary_residuals', plotFormats);
        catch err
            fprintf('   Could not save the residual plot: %s\n', err.message);
        end
    end

    % This case's solution plots, also saved before the next case. What
    % visualizeMySolution prints goes to the solution stats file, so the
    % table continues uninterrupted.
    if built && visualize && ~isempty(uRef)
        reference = struct('uDirect', uRef, 'directSolveTime', res(t, col.time_direct));
        % pcg and substructuring, once, drawn with the subdomains without
        % overlap (m = 0), as they don't use the overlap
        for k = 1:size(basePlots, 1)
            plotSolution(basePlots{k, 1}, A, b, I1, I2, Gamma, [I1; Gamma], [I2; Gamma], ...
                         x1, y1, x2, y2, a, n, 0, c, sourceFcn, reference, basePlots{k, 3}, ...
                         domainName, plotDir, sprintf('n%03d_%s', n, basePlots{k, 2}), ...
                         plotFormats, statsFile);
        end
        % Both Schwarz methods and AS-pcg, with this case's overlap
        for k = 1:3
            if ~isempty(sol{k})         % empty: this method failed on this case
                plotSolution(sol{k}, A, b, I1, I2, Gamma, J1, J2, x1, y1, x2, y2, a, n, m, c, ...
                             sourceFcn, reference, methodLabels{k + 1}, domainName, plotDir, ...
                             sprintf('n%03d_m%g_%s', n, m, methodTags{k + 1}), plotFormats, ...
                             statsFile);
            end
        end
    end

    % Copy this case's new and changed files (CSV, logs, plots) to MATLAB Drive
    copyToDrive(runDir, driveDir);
    clear A b I1 I2 J1 J2 Gamma sol basePlots reference
end

%% Final table (the CSV and plots were already saved after every case)
results = checkpoint(csvFile, saveCSV, domainCol, res, colNames, nCases);
fprintf('\n');
disp(results)
if saveCSV
    fprintf('Results are in %s\n', csvFile);
end
if makePlots || visualize
    fprintf('Figures are in %s\n', plotDir);
end
if visualize
    fprintf('What visualizeMySolution printed for each plot is in %s\n', statsFile);
end
if makePlots && isgraphics(figSum)
    close(figSum);                      % saved after every case, never shown
end
if makePlots && isgraphics(figRes)
    close(figRes);
end

fprintf('\nTotal time: %.2f h. All results for this run are in %s\n', toc(tAll)/3600, runDir);
if ~isempty(driveDir)
    fprintf('and in %s\n', driveDir);
end
diary off
copyToDrive(runDir, driveDir);          % the finished log

%% Local functions of this driver

function [out, tBest] = timeRuns(fun, nOut, nRepeats)
% Runs fun nRepeats times; returns its nOut outputs (from the last run)
% and the fastest run time.
    out = cell(1, nOut);
    tBest = inf;
    for r = 1:nRepeats
        tStart = tic;
        [out{1:nOut}] = fun();
        tBest = min(tBest, toc(tStart));
    end
end

function [x, flag, relres, iter] = icholPcg(A, b, tol, maxit)
% pcg with an incomplete Cholesky preconditioner, built here so that its
% cost is part of pcg's run time, from a zero initial guess.
    L = ichol(A, struct('type', 'ict', 'droptol', 1e-2));
    [x, flag, relres, iter] = pcg(A, b, tol, maxit, L, L', zeros(size(b)));
end

function fig = hiddenFigure(varargin)
% A figure that stays hidden while the script runs (saveFigure makes its
% .fig file open visible).
    fig = figure(varargin{:}, 'Visible', 'off');
end

function drawOverlapSummary(fig, results, memBudgetGB)
% Redraws the summary into fig from the cases done so far, against the
% overlap m: the iterations of pcg, substructuring (when it runs PCG), both
% Schwarz methods and AS-pcg, and the run time, error relative to A\b and
% peak memory of pcg, substructuring, both Schwarz methods and AS-pcg. pcg
% and substructuring don't use the
% overlap (they ran once), so theirs are flat lines. As in
% Lap2DFixedWorkersScalingSubdomains, A\b, the reference, is left out, and a
% run that didn't converge or failed is a red cross (see methodLines).
    clf(fig);
    rows = sortedRows(results, ~isnan(results.N), 'm');
    if isempty(rows)
        return
    end
    x = rows.m;
    n = rows.n(1);
    [tags, labels, colors, markers] = methodStyle();
    iterative = [2, 3, 4, 5, 6];        % pcg, substructuring, the two Schwarz methods, AS-pcg
    if ~any(rows.iters_Substructuring > 0)
        iterative(iterative == 3) = [];  % S formed and solved directly: no iterations
    end
    compared = 2:numel(tags);           % pcg, substructuring, both Schwarz methods, AS-pcg
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % Iterations
    ax = nexttile(tl);
    hl = methodLines(ax, x, rows, 'iters_', tags, iterative, colors, markers);
    overlapAxes(ax, x, 'Iterations', sprintf('n = %d: iterations', n));
    statusLegend(ax, hl, labels(iterative), 'best');

    % Run time
    ax = nexttile(tl);
    hl = methodLines(ax, x, rows, 'time_', tags, compared, colors, markers);
    overlapAxes(ax, x, 'Time (s)', sprintf('n = %d: run time', n));
    statusLegend(ax, hl, labels(compared), 'best');

    % Error relative to the direct solve
    ax = nexttile(tl);
    hl = methodLines(ax, x, rows, 'err_', tags, compared, colors, markers);
    overlapAxes(ax, x, '||u - u_{direct}|| / ||u_{direct}||', sprintf('n = %d: error', n));
    statusLegend(ax, hl, labels(compared), 'best');

    % Peak memory of each method, with the memory budget as a dashed line
    ax = nexttile(tl);
    hl = methodLines(ax, x, rows, 'mem_', tags, compared, colors, markers);
    yline(ax, memBudgetGB, '--', sprintf('%g GB budget', memBudgetGB), ...
          'Color', [0.5 0.5 0.5], 'LabelHorizontalAlignment', 'left');
    overlapAxes(ax, x, 'Peak memory (GB)', sprintf('n = %d: peak memory', n));
    mem = memBudgetGB;
    for q = compared
        mem = [mem; rows.(['mem_' tags{q}])]; %#ok<AGROW>
    end
    mem = mem(isfinite(mem) & mem > 0);
    ylim(ax, [min(mem)/1.5, max(mem)*1.5]);     % keeps the budget line in view
    statusLegend(ax, hl, labels(compared), 'northwest');
end

function drawResidualSummary(fig, results, tol)
% Redraws the residuals into fig from the cases done so far, against the
% overlap m: the true relative residual of pcg, substructuring, both Schwarz
% methods and AS-pcg, with the tolerance tol, and their true absolute
% residual, with its equivalent tol*||b||_2 (as in
% Lap2DFixedWorkersScalingSubdomains, which plots them against k). A\b, the
% reference, is left out; a run that didn't converge or failed is a red
% cross.
    clf(fig);
    rows = sortedRows(results, ~isnan(results.N), 'm');
    if isempty(rows)
        return
    end
    n = rows.n(1);
    [tags, labels, colors, markers] = methodStyle();
    compared = 2:numel(tags);
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for absolute = [false true]
        ax = nexttile(tl);
        [hl, yLab] = residualPanel(ax, rows.m, rows, tags, compared, ...
                                   colors, markers, tol, absolute);
        overlapAxes(ax, rows.m, yLab, sprintf('n = %d: %s', n, yLab));
        statusLegend(ax, hl, labels(compared), 'best');
    end
end

function overlapAxes(ax, x, yLab, ttl)
% Log scales, ticks at the m values, grid, box and labels for one panel
% (as logAxes in Benchmark_Mesh, against m instead of n).
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xticks(ax, unique(x));
    xtickangle(ax, 45);
    grid(ax, 'on');
    box(ax, 'on');
    xlabel(ax, 'm (overlap in grid layers)');
    ylabel(ax, yLab);
    title(ax, ttl);
end

% The functions from here to the shared block are copied unchanged from
% Lap2DFixedWorkersScalingSubdomains, so the drivers record and plot
% their results the same way.

function names = scalabilityColumns()
% This driver's columns of the results CSV, after the shared ones of
% csvColumns:
%   k, nRows, nCols   the number of subdomains, in nRows rows and nCols
%                     columns
%   xSub, ySub        the size of each subdomain; the domain is
%                     (nCols*xSub) x (nRows*ySub)
%   c, omega          the Dirichlet value and the relaxation parameter of
%                     additive Schwarz (Benchmark_Mesh, Benchmark_Geometry
%                     and Benchmark_Overlap use c = 1 and omega = 0.5)
%   workers           the thread workers and computational threads of pcg,
%                     substructuring, both Schwarz methods and AS-pcg
%                     (nThreads; A\b runs on all cores)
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

function hl = methodLines(ax, x, rows, prefix, tags, which, colors, markers)
% Converged values: filled method-specific markers and solid lines.
% Unsuccessful finite values: red X, no solid connection across failures.
% Missing/untested values: no marker. Zero cannot be shown on log axes.
    hold(ax, 'on');
    x = x(:);
    hl = gobjects(1, numel(which));
    badX = [];
    badY = [];
    for i = 1:numel(which)
        q = which(i);
        tag = tags{q};
        y = rows.([prefix tag]);
        status = rows.(['status_' tag]);
        valid = isfinite(x) & x > 0 & isfinite(y) & y > 0;
        good = valid & status == 1;
        bad = valid & (status == 0 | status == -1);
        yGood = y;
        yGood(~good) = NaN;
        hl(i) = plot(ax, x, yGood, [markers{q} '-'], ...
                     'Color', colors(q, :), 'MarkerFaceColor', colors(q, :));
        if any(bad)
            % A dashed segment retains the method colour for identification.
            % Only join adjacent recorded points involving a failed solve.
            for j = 1:numel(x)-1
                if (good(j) || bad(j)) && (good(j+1) || bad(j+1)) && (bad(j) || bad(j+1))
                    plot(ax, x(j:j+1), y(j:j+1), '--', 'Color', colors(q, :), ...
                         'HandleVisibility', 'off');
                end
            end
            badX = [badX; x(bad)]; %#ok<AGROW>
            badY = [badY; y(bad)]; %#ok<AGROW>
        end
    end
    % Overlay all X markers last so no other method's line covers them.
    if ~isempty(badX)
        plot(ax, badX, badY, 'x', 'Color', [0.85 0.10 0.10], ...
             'MarkerSize', 9, 'LineWidth', 1.8, 'LineStyle', 'none', ...
             'Tag', 'nonconvergedMarker', 'HandleVisibility', 'off');
    end
end

function statusLegend(ax, hl, labels, location)
% Add one status key per panel, only if an unsuccessful point is present.
    ht = findall(ax, 'Tag', 'residualTolerance');
    if ~isempty(ht)
        hl = [hl, reshape(ht(1), 1, [])];
        labels = [labels, {'Tolerance threshold'}];
    end
    if ~isempty(findall(ax, 'Tag', 'nonconvergedMarker'))
        hx = plot(ax, NaN, NaN, 'x', 'Color', [0.85 0.10 0.10], ...
                  'MarkerSize', 9, 'LineWidth', 1.8, 'LineStyle', 'none');
        hl = [hl, hx];
        labels = [labels, {'Not converged / failed'}];
    end
    legend(ax, hl, labels, 'Location', location, 'Interpreter', 'none');
end

function [hl, yLab] = residualPanel(ax, x, rows, tags, which, colors, markers, tol, absolute)
    if absolute
        prefix = 'absres_';
        yLab = 'Absolute residual';
    else
        prefix = 'relres_';
        yLab = 'Relative residual';
    end
    hl = methodLines(ax, x, rows, prefix, tags, which, colors, markers);
    if absolute
        % Equivalent absolute stopping threshold varies with ||b||_2.
        % For b = 0, assessSolution uses 1 instead of ||b||_2.
        bn = rows.bNorm;
        bn(bn == 0) = 1;
        threshold = tol * bn;
        if all(isfinite(threshold) & threshold > 0) && all(threshold == threshold(1))
            yline(ax, threshold(1), '--k', 'tol * ||b||_2', 'Tag', 'residualTolerance');
        else
            threshold(~isfinite(threshold) | threshold <= 0) = NaN;
            plot(ax, x, threshold, '--k', 'Tag', 'residualTolerance');
        end
    else
        yline(ax, tol, '--k', sprintf('tol = %.0e', tol), 'Tag', 'residualTolerance');
    end
    vals = thresholdValues(rows, tol, absolute);
    for q = which
        vals = [vals; rows.([prefix tags{q}])]; %#ok<AGROW>
    end
    vals = vals(isfinite(vals) & vals > 0);
    if ~isempty(vals)
        ylim(ax, [min(vals)/1.5, max(vals)*1.5]);
    end
end

function vals = thresholdValues(rows, tol, absolute)
    if absolute
        bn = rows.bNorm;
        bn(bn == 0) = 1;
        vals = tol*bn;
    else
        vals = tol;
    end
end

function rows = sortedRows(T, mask, key)
% The rows of the table T where mask is true, sorted by the column key.
    rows = T(mask, :);
    [~, order] = sort(rows.(key));
    rows = rows(order, :);
end

%% Local functions shared by Benchmark_Mesh and Benchmark_Geometry
% Common utilities from the other drivers. assessSolution additionally
% returns the absolute residual for this driver's residual plots.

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