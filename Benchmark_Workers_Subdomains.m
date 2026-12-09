%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%    AI ACKNOWLEDGEMENT     %%%
%%%    ------------------     %%%
%%%  CREATED IN PART THROUGH  %%%
%%%    THE COMBINED USE OF    %%%
%%%    CLAUDE AND CHATGPT     %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Benchmark_Workers_Subdomains.m
% Driver script: the best number of subdomains k for a fixed problem, on
% every number of workers. One 12 x 12 square, with the same source and the
% same grid, and so the same N unknowns at each n, is split by
% Construct_kRectangles into q x q square subdomains, in five layouts: 1x1
% (k = 1, the whole square: no decomposition), 2x2 (k = 4, subdomains of
% 6 x 6), 3x3 (9, 4 x 4), 4x4 (16, 3 x 3) and 6x6 (36, 2 x 2). Every layout
% runs on the grids n = 8, 16, 32 and 64 (N = 9,025, 36,481, 146,689 and
% 588,289), and each such case on 1, 2, 4, 8, 16 and 24 workers, so at each
% fixed N the CSV gives each method's run time against k on every worker
% count (the best k for that worker count: best_k_nNNN) and its strong
% scaling for every k (speedup_nNNN).
% Lap2DFixedWorkersScalingSubdomains instead keeps every subdomain 2 x 2, so
% there the domain and N grow with k.
% Running on p workers gives every method the same p cores: a thread pool
% of p workers for the parfor loops over subdomains (in substructuring, both
% Schwarz methods and AS-pcg), and p computational threads for MATLAB's
% built-in functions (A\b, the dense interface solve in substructuring,
% sparse products, vector operations). With k < p the parfor loops leave
% p - k workers idle; that is part of what is measured. Worker counts are
% physical cores: MATLAB starts no thread pool with more workers than the
% machine has physical (performance) cores, so larger counts are skipped,
% with a note in the log.
% The source is a Gaussian (peak 1, width 1) at the centre of the square: a
% cross point of the interfaces in the 2x2, 4x4 and 6x6 layouts, and the
% middle of the centre subdomain in 3x3. The Dirichlet value on the outer
% boundary is c = 0. For the Schwarz methods each subdomain is extended by
% m = n/4 grid layers (a quarter of a unit past each of its edges, but not
% past the outer boundary), the same in every layout, so that only the
% number of subdomains changes from one layout to the next; that is an
% eighth of the width of the smallest subdomains (6x6).
% With k = 1 there is no interface: substructuring is one Cholesky solve of
% A, and one Schwarz sweep, or one AS-pcg iteration, solves the system
% exactly, so 1x1 is the no-decomposition baseline.
%
% Additive Schwarz is the Richardson iteration u <- u + omega*B*(b - A*u),
% with B = sum_k R_k'*inv(A(Jk,Jk))*R_k, so each sweep multiplies the error
% by I - omega*P, where P = B*A. P has real eigenvalues in [lambdaMin,
% lambdaMax], and the spectral radius max|1 - omega*lambda| is smallest at
% omega_opt = 2/(lambdaMin + lambdaMax). For every case eigs finds lambdaMin
% and lambdaMax (once per case, on all cores; recorded as time_eigs, and not
% part of additive Schwarz's run time), and additive Schwarz runs at that
% case's omega_opt (useOmegaOpt) or at omegaFixed on every case. Where four
% subdomains meet, a vector supported in their common overlap lies in all
% four subspaces, so lambdaMax = 4 for 2x2 and beyond, and a fixed omega
% converges on every layout only below 2/4 = 0.5. Measured at n = 16 and 32,
% omega_opt is 0.487 to 0.495 on those layouts (lambdaMin falls from about
% 0.10 for 2x2 to 0.04 for 6x6): omegaFixed = 0.45, as in
% Lap2DFixedWorkersScalingSubdomains, takes 9 to 10% more sweeps there,
% and 0.48 takes 2 to 3% more. For 1x1, P = I and omega_opt = 1 (one sweep
% is exact); a fixed omega below 0.5 takes about 30 sweeps there instead.
%
% Setup and iterations are timed separately (splitSetup), without changing
% any solver: each iterative method (pcg, both Schwarz methods and AS-pcg)
% is timed again with its iteration limit set to 1. With T its run time to
% convergence in iters iterations and T1 its run time stopped after one
% iteration, its time per iteration is (T - T1)/(iters - 1), and its setup
% (ichol, or the subdomain factorizations) is T1 less one iteration. This
% costs one more setup per method and row. A method that converged in one
% iteration (as at k = 1) can't be split: its whole run time is its setup.
%
% The tolerance, iteration limit, timing, peak-memory measurement, output
% folders, figure handling and plotting conventions are those of
% Lap2DFixedWorkersScalingSubdomains, Benchmark_Mesh and Benchmark_Overlap,
% and the first 65 CSV columns are theirs, so the CSVs can be stacked on
% those columns. This driver's rows have study = 5, and its own columns come
% last. Unsuccessful solves are kept and drawn as red Xs. On these grids
% round-off stays far below the tolerance (relres_direct, A\b's own
% relative residual, is below about 1e-11).
%
% The methods, each timed on every worker count (every iterative one from a
% zero initial guess):
%   A\b               the direct solve; on all cores, it is also the
%                     reference for every error
%   pcg (ichol)       pcg with an incomplete Cholesky preconditioner
%   Substructuring    the interface (Schur complement) system solved by PCG,
%                     preconditioned by C = A(Gamma, Gamma), without forming S
%                     (substructuringCG = true, the default), or S formed and
%                     solved directly (false)
%   multSchwarz       multiplicative Schwarz
%   addSchwarz        additive Schwarz, at omega_opt or omegaFixed
%   AS-pcg            pcg preconditioned by one-level additive Schwarz on the
%                     same overlapping subdomains (addSchwarzPCG; no omega)
% A\b and pcg don't use the subdomains, but each layout numbers the
% unknowns its own way (subdomain by subdomain, then the interface), and
% that ordering changes ichol's preconditioner, so they too run per layout.
% Every run time includes the method's setup.
%
% Each case (a layout at one n) is built once, on all cores, with its
% reference A\b and its omega_opt; then every method runs on each worker
% count in turn. Everything is saved as soon as each row is done, before the
% next one starts, so an interrupted run keeps what it finished: the CSV
% (one row per case and worker count), the plots, the log and the solution
% statistics. Each run gets its own folder, named by runName (with the date
% and time, to the minute, added unless addTimestamp is false), holding
% runName.csv, the plots in runName_plots, a log of everything printed in
% runName_log.txt, and every method's errors against A\b and residuals, for
% each case, in runName_solution_stats.txt. It is written locally ('DD
% results' in the current folder, by default), and after every row its new
% and changed files are copied to the same folder in your MATLAB Drive.
% No figure window ever opens: every figure is drawn hidden, saved (.png
% and .fig; the .fig files open visible) and closed. The plots are
%   layouts                    the five layouts, with one subdomain's overlap
%   nNNN_QxQ_solution          one per case: the source, the A\b solution
%                              and each method's error (first worker count)
%   summary_subdomains         iterations, run times (on the fewest and the
%                              most workers) and peak memory against k, one
%                              row of panels per n
%   summary_residuals          true relative and absolute residuals against
%                              k (first worker count), one row per n
%   best_k_nNNN                the run time against k of each method that uses
%                              the subdomains (substructuring, both Schwarz
%                              methods, AS-pcg), one line per worker count,
%                              with the fastest k on each worker count ringed
%   setup_iterations_nNNN      both Schwarz methods' and AS-pcg's run time,
%                              setup and iterations against k, on the fewest
%                              and the most workers
%   iterations_vs_k            each iterative method's iterations against k,
%                              one line per n
%   speedup_nNNN               each method's speed-up against the number of
%                              workers, one line per layout
%   time_vs_workers_nNNN       each layout's run times against the number of
%                              workers, one line per method
% A\b is the reference: it is in the CSV, the console and the solution
% statistics, but not in these plots. (visualizeMySolution draws only
% T-shapes, so this driver plots the solutions itself.)
%
% For each case and worker count it reports (in the CSV):
%   the shared columns of the other drivers (see csvColumns): domain (the
%   layout and its subdomains' size); x1, y1, x2, y2 and a (a T-shape's
%   sizes, so empty here); n, m, h and study (5); N and NC (the numbers of
%   unknowns and of interface unknowns, cross points included); the time
%   and peak memory of building the system (on all cores, once per case);
%   and for each method the error relative to the reference A\b, the run
%   time (setup included; the fastest of nRepeats runs), the iterations, the
%   peak memory, the true relative residual and a status (1 converged, 0 not
%   converged, -1 failed);
%   then the columns of Lap2DFixedWorkersScalingSubdomains (see
%   scalabilityColumns and residualColumns): k, nRows, nCols, xSub, ySub, c,
%   omega (the one additive Schwarz used), workers, poolWorkers,
%   relres_direct, the same columns for AS-pcg as for pcg, cgTol, bNorm and
%   absres_* for all six methods;
%   and last this driver's own (see fixedProblemColumns): lambdaMin,
%   lambdaMax, omegaOpt and time_eigs (the same in every row of a case), and
%   setup_* and periter_* for pcg, both Schwarz methods and AS-pcg.
% At the end, the console gets each method's speed-up from the fewest
% workers to the most, and, for each method that uses the subdomains, its
% fastest k on every n and worker count.
% Memory is small: the largest case (6x6 at n = 64, NC = 7,645) needs about
% 1 GB, most of it for substructuring's dense S when substructuringCG is
% false and S is formed.
%
% Requires on the MATLAB path:
%   Construct_kRectangles.m    [A, b, Ik, Gamma, Jk, gridInds] = ...
%                              Construct_kRectangles(x, y, k, n, sourceFcn, c, m, nRows)
%   Substructuring.m       [u, iters] = Substructuring(A, b, Ik, Gamma, enableCG, ...
%                                                  tol, maxit)
%   multSchwarz.m          [u, iters] = multSchwarz(A, b, Jk, tol, maxSweeps, uInit)
%   addSchwarz.m           [u, iters] = addSchwarz(A, b, Jk, tol, maxSweeps, uInit, omega)
%   addSchwarzPCG.m        [x, flag, relres, iter] = addSchwarzPCG(A, b, Jk, tol, maxIters)
%   Construct_gaussSource.m          sourceFcn = Construct_gaussSource(xo, yo, peak, width)
% and, for the thread pools, R2022b or later with the Parallel Computing
% Toolbox (without it the parfor loops run on one core, and poolWorkers is 0).

clear; clc;

%% Settings
runName      = 'find_optimal_num_subdomains'; % names this run's folder and files,
                                     % e.g. 'Nov_30_Fixed_Domain_Test'
addTimestamp = true;       % add the date and time (to the minute) to the folder name, so no
                           % run overwrites another; false: a folder of the same name is
                           % reused, its CSV and plots are overwritten and its logs are added to

% The domain, the same for every layout: domainW x domainH (whole numbers)
domainW = 12;
domainH = 12;
% The layouts, in the order they run: [rows, columns] of subdomains, each
% (domainW/columns) x (domainH/rows), which must be whole numbers; square
% layouts of the square keep every subdomain square
layouts     = [1 1
               2 2
               3 3
               4 4
               6 6];

nList      = [8 16 32 64 128];    % the grids (h = 1/n): every layout at the first n, then the next;
                                  % adding 128 (N = 2,356,225) adds roughly 3 to 5 hours
overlap    = 0.25;                % m = overlap*n grid layers in every layout, as Benchmark_Mesh's study 1
workerList = [1 2 4 5 8 16 24 48];     % worker counts (physical cores), each run on every case;
                                  % the speed-ups are relative to the first

peak  = 1;                 % the Gaussian source, at the centre of the domain
width = 1;
c            = 0;          % Dirichlet value on the outer boundary
cgTol        = 1e-8;       % tolerance for pcg, AS-pcg and the Schwarz iterations
maxIter      = 3000;       % iteration limit for all four, as in the other drivers (additive
                           % Schwarz on 6x6 needs about 940 sweeps at n = 32)
useOmegaOpt  = true;       % true: additive Schwarz at each case's theoretical optimum omega
                           % (from eigs); false: at omegaFixed on every case
omegaFixed   = 0.45;       % used when useOmegaOpt is false (or eigs fails); any omega below
                           % 0.5 converges on every layout (see above)
substructuringCG = true;   % substructuring: true solves its interface system by PCG without
                           % forming S (its iterations go in iters_Substructuring); false
                           % forms S and solves it directly
splitSetup   = true;       % also time each iterative method stopped after one iteration, to
                           % split its run time into setup and iterations
nRepeats     = 5;          % timed runs per method; the fastest is kept
useParallel  = true;       % run the parfor loops on thread pools (Parallel Computing Toolbox)
quickTest    = false;      % true: a quick check at n = 8 and 16, on up to 4 workers
saveCSV      = true;       % write the results table to runName.csv after every row
makePlots    = true;       % plot iterations, run times, speed-ups and peak memory
memBudgetGB  = 29;         % memory budget, drawn on the memory plot
maxDenseGB   = 20;         % substructuring is skipped (its columns left empty) when its dense
                           % S and the copy its solve makes would need more than this:
                           % 16*NC^2 bytes, so for NC above about 36,000
                           % (only when substructuringCG is false, as S is then formed)
visualize    = true;       % plot each case's source, A\b solution and errors
plotFormats  = {'png', 'fig'};   % file types each figure is saved as
localRoot    = '';         % local folder for each run's results; '' = 'DD results' in the current folder
resultsRoot  = '';         % MATLAB Drive folder they are copied to; '' = 'DD results' in your MATLAB Drive

if quickTest
    nList = [8 16];
    workerList = workerList(workerList <= 4);
end
assert(size(layouts, 2) == 2, 'layouts needs two columns (rows, columns).');
assert(all(mod(domainW ./ layouts(:, 2), 1) == 0) && all(mod(domainH ./ layouts(:, 1), 1) == 0), ...
       'Every layout must split the domain into subdomains of whole-number sizes.');
assert(all(mod(overlap*nList, 1) == 0), 'overlap*n must be a whole number for every n.');
validateattributes(omegaFixed, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
% Each layout's name, the CSV's domain column: the layout and its subdomains' size
layoutNames = arrayfun(@(L) sprintf('%dx%d (%gx%g subdomains)', layouts(L, 1), layouts(L, 2), ...
                                    domainW/layouts(L, 2), domainH/layouts(L, 1)), ...
                       1:size(layouts, 1), 'UniformOutput', false);
layoutNames(prod(layouts, 2) == 1) = {sprintf('1x1 (one %gx%g domain)', domainW, domainH)};

%% Output folders: one per run, written locally and copied to MATLAB Drive
% Every file is written to the local folder first, so the results are kept
% even if MATLAB Drive is unavailable; after every row the new and changed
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
    fprintf('and are copied after every row to %s\n', driveDir);
end
tAll = tic;

%% Cores and threads
% Building the systems, the reference A\b, eigs and the plots use every
% core; the methods use the cores of the worker count they are timed on.
maxNumCompThreads('automatic');     % all cores, undoing any limit left from an earlier run
allCompThreads = maxNumCompThreads;  % MATLAB's count of this machine's physical cores
usePool = useParallel && ~isempty(ver('parallel'));
tooMany = workerList > allCompThreads;
if any(tooMany)
    fprintf(['This machine has %d physical cores, so the worker counts %s are skipped ' ...
             '(MATLAB starts no thread pool larger than that)\n'], allCompThreads, ...
            mat2str(workerList(tooMany)));
    workerList = workerList(~tooMany);
end
if usePool
    fprintf(['Worker counts %s: on each, every method gets a thread pool of that many ' ...
             'workers and as many\ncomputational threads; building the systems, the ' ...
             'reference A\\b, eigs and the plots use all %d cores\n'], mat2str(workerList), ...
            allCompThreads);
else
    fprintf(['No thread pools (useParallel is false, or no Parallel Computing Toolbox): the ' ...
             'parfor loops run on one core,\nand only the computational threads follow the ' ...
             'worker counts %s\n'], mat2str(workerList));
end
if useOmegaOpt
    fprintf(['Additive Schwarz runs at each case''s theoretical optimum omega (omegaFixed = %g ' ...
             'if eigs fails)\n'], omegaFixed);
else
    fprintf('Additive Schwarz runs at omega = %g on every case\n', omegaFixed);
end

%% Warm-up system
% What is slow only the first time (compiling each code path, the first
% parfor loops on a new pool) isn't timed: every method runs once on this
% small system (the layout of the most subdomains, with subdomains of 2 x 2
% at n = 2), after each change of pool, before anything is timed; eigs runs
% on it once here.
[~, iBig] = max(prod(layouts, 2));
[A0, b0, Ik0, Gamma0, Jk0] = Construct_kRectangles(2, 2, prod(layouts(iBig, :)), 2, ...
                                               Construct_gaussSource(1, 1, peak, width), c, 1, ...
                                               layouts(iBig, 1));
warm = {A0, b0, Ik0, Gamma0, Jk0};
clear A0 b0 Ik0 Gamma0 Jk0
warmUp(warm{:}, cgTol, maxIter, omegaFixed);
[~, ~] = schwarzSpectrum(warm{1}, warm{5});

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

% The layouts, drawn once (the overlap is overlap units at every n)
if makePlots
    saveDrawing(@(fig) drawLayouts(fig, layouts, layoutNames, domainW, domainH, overlap, width), ...
                'layouts', [50, 50, 1500, 900], plotDir, plotFormats);
end

%% Run the study
nLayouts  = size(layouts, 1);
nTotal    = numel(nList) * nLayouts * numel(workerList);
domainCol = cell(nTotal, 1);        % the CSV's 'domain' column: each row's layout
% The columns of Lap2DFixedWorkersScalingSubdomains's, Benchmark_Mesh's and
% Benchmark_Overlap's CSVs (see csvColumns, scalabilityColumns and
% residualColumns), after the text column 'domain', so the CSVs can be
% stacked, then this driver's own
colNames = [csvColumns(), scalabilityColumns(), residualColumns(), fixedProblemColumns(), ...
            substructuringColumns()];
col = cell2struct(num2cell(1:numel(colNames)), colNames, 2);   % col.time_pcg = that column's index
res = nan(nTotal, numel(colNames));

[methodTags, methodLabels] = methodStyle();   % A\b, pcg, substructuring, mult., add., AS-pcg
nMethods = numel(methodTags);
nOut     = [1, 4, 2, 2, 2, 4];     % the outputs each method returns
flagOut  = [0, 2, 0, 0, 0, 2];     % which of them is pcg's flag (0: none)
itersOut = [0, 4, 2*substructuringCG, 2, 2, 4];   % which of them is the iteration count
                                   % (0: none; substructuring's only when it runs PCG)
memCols  = cellfun(@(tag) col.(['mem_' tag]), methodTags);

% Console table: one row per worker count, under a heading for each case.
% Each heading is centred over its column, and the rows use the same widths.
ctr    = @(s, w) [blanks(floor((w - numel(s))/2)), s, blanks(ceil((w - numel(s))/2))];
rowFmt = ['%7d %4d | %8.2f' repmat(' | %5d %8.2f', 1, 5) ' | %6.1f | %5s\n'];
hdr1 = [blanks(12) ' | ' ctr('A\b', 8) ' | ' ctr('pcg (ichol)', 14) ' | ' ctr('Subst.', 14) ...
        ' | ' ctr('Mult. Schwarz', 14) ' | ' ctr('Add. Schwarz', 14) ' | ' ctr('AS-pcg', 14) ...
        ' | ' ctr('peak', 6)];
hdr2 = [ctr('workers', 7) ' ' ctr('pool', 4) ' | ' ctr('time', 8) ...
        repmat([' | ' ctr('iters', 5) ' ' ctr('time', 8)], 1, 5) ...
        ' | ' ctr('GB', 6) ' | ' ctr('done', 5)];
tableHead = sprintf('%s\n%s\n%s\n', hdr1, hdr2, repmat('-', 1, numel(hdr2)));
fprintf(['\nTimes in seconds (setup included), the fastest of %d runs; iters = iterations; ' ...
         'pool = the thread workers that ran (0: none);\npeak = the most memory MATLAB used ' ...
         'in the row; done = the clock time each row finished. The errors against A\\b, ' ...
         'the residuals,\nthe statuses and the setup and iteration times are in the CSV. ' ...
         'Started at %s\n'], nRepeats, char(datetime('now', 'Format', 'HH:mm')));

t = 0;                     % rows done
skipped = [];              % worker counts no thread pool could be started for
for n = nList
    m = overlap*n;
    h = 1/n;
    for L = 1:nLayouts
        nRows = layouts(L, 1);
        nCols = layouts(L, 2);
        k = nRows*nCols;
        name = layoutNames{L};
        xSub = domainW/nCols;           % this layout's subdomains: xSub x ySub
        ySub = domainH/nRows;
        geom = layoutGeometry(nRows, nCols, xSub, ySub, overlap, width);
        sourceFcn = Construct_gaussSource(domainW/2, domainH/2, peak, width);   % at the domain's centre
        caseNotes = {};
        built = false;
        uRef = [];
        tRef = NaN;
        caseCols = nan(1, 4);           % N, NC, time_build, mem_build: the same in every row
        spec = nan(1, 4);               % lambdaMin, lambdaMax, omegaOpt, time_eigs: likewise

        % Build the system and the overlapping subdomains, on all cores
        maxNumCompThreads(allCompThreads);
        resetMem();
        tBuild = tic;
        try
            [A, b, Ik, Gamma, Jk, gridInds] = Construct_kRectangles(xSub, ySub, k, n, sourceFcn, ...
                                                                c, m, nRows);
            built = true;
            caseCols(1:3) = [size(A, 1), numel(Gamma), toc(tBuild)];
        catch err
            caseNotes{end + 1} = sprintf('Construct_kRectangles failed: %s', err.message); %#ok<SAGROW>
        end
        caseCols(4) = memPeak();

        % The reference for every error: A\b, once per case, on all cores
        if built
            try
                tStart = tic;
                uRef = A \ b;
                tRef = toc(tStart);
            catch err
                caseNotes{end + 1} = sprintf(['A\\b (the reference) failed, so there are no ' ...
                                              'errors: %s'], err.message); %#ok<SAGROW>
            end
        end

        % Additive Schwarz's omega: this case's theoretical optimum
        % 2/(lambdaMin + lambdaMax), from the extreme eigenvalues of P = B*A
        % (eigs, on all cores), or omegaFixed
        omega = omegaFixed;
        if built
            try
                tEig = tic;
                [lambdaMin, lambdaMax, eigFlag] = schwarzSpectrum(A, Jk);
                spec = [lambdaMin, lambdaMax, 2/(lambdaMin + lambdaMax), toc(tEig)];
                if eigFlag ~= 0
                    caseNotes{end + 1} = ['eigs did not reach its tolerance, so omega_opt ' ...
                                          'may be inexact']; %#ok<SAGROW>
                end
            catch err
                caseNotes{end + 1} = sprintf('eigs failed, so omega_opt is unknown: %s', ...
                                             err.message); %#ok<SAGROW>
            end
            if useOmegaOpt
                if isfinite(spec(3))
                    omega = spec(3);
                else
                    caseNotes{end + 1} = sprintf('additive Schwarz uses omegaFixed = %g instead', ...
                                                 omegaFixed); %#ok<SAGROW>
                end
            end
            if isfinite(spec(2)) && omega >= 2/spec(2)
                caseNotes{end + 1} = sprintf(['omega = %g is not below 2/lambda_max = %.3g, so ' ...
                                              'additive Schwarz will not converge'], omega, ...
                                             2/spec(2)); %#ok<SAGROW>
            end
        end

        % This case's heading
        fprintf('\n%g x %g split %s, k = %d; n = %d (h = %.3g), m = %d', domainW, domainH, ...
                name, k, n, h, m);
        if built
            nJ = cellfun(@numel, Jk);
            fprintf(': N = %d, NC = %d, overlapping subdomains of %d to %d unknowns\n', ...
                    size(A, 1), numel(Gamma), min(nJ), max(nJ));
            fprintf('   built in %.1f s; the reference A\\b on %d threads took %.2f s\n', ...
                    caseCols(3), allCompThreads, tRef);
            if isfinite(spec(3))
                fprintf(['   lambda_min(P) = %.4g, lambda_max(P) = %.4g (eigs: %.1f s), so ' ...
                         'omega_opt = %.4g; additive Schwarz uses omega = %.4g\n'], spec(1), ...
                        spec(2), spec(4), spec(3), omega);
            end
        else
            fprintf('\n');
        end
        if ~isempty(caseNotes)
            fprintf('   %s\n', caseNotes{:});
        end
        fprintf('%s', tableHead);

        plotted = false;                % the solutions are plotted for the first worker count
        for p = workerList
            if ismember(p, skipped)
                continue
            end
            poolSize = 0;
            if built && usePool
                poolSize = useThreadPool(p);
                if poolSize ~= p
                    fprintf(['   No thread pool of %d workers could be started, so %d workers ' ...
                             'is skipped from here on\n'], p, p);
                    skipped(end + 1) = p; %#ok<SAGROW>
                    continue
                end
            end
            t = t + 1;
            notes = {};
            domainCol{t} = name;
            % study 5: one domain, the layout and the worker count varied,
            % m = overlap*n; x1, y1, x2, y2 and a (a T-shape's sizes) stay empty
            res(t, [col.n, col.m, col.h, col.study]) = [n, m, h, 5];
            res(t, [col.N, col.NC, col.time_build, col.mem_build]) = caseCols;
            res(t, [col.k, col.nRows, col.nCols, col.xSub, col.ySub, col.c, col.omega, ...
                    col.workers, col.poolWorkers, col.cgTol]) = [k, nRows, nCols, xSub, ySub, ...
                                                                 c, omega, p, poolSize, cgTol];
            res(t, [col.lambdaMin, col.lambdaMax, col.omegaOpt, col.time_eigs]) = spec;
            res(t, col.cg_Substructuring) = substructuringCG;

            sol = cell(1, nMethods);    % the solutions, kept for the plots
            missing = repmat({'failed'}, 1, nMethods);   % why a method has no solution
            if built
                res(t, col.bNorm) = norm(b, 2);
                % Every method on p computational threads (and the pool of p
                % workers), after a warm-up on this pool
                maxNumCompThreads(p);
                warmUp(warm{:}, cgTol, maxIter, omegaFixed);
                runs = {@() A \ b, ...
                        @() icholPcg(A, b, cgTol, maxIter), ...
                        @() Substructuring(A, b, Ik, Gamma, substructuringCG, cgTol, maxIter), ...
                        @() multSchwarz(A, b, Jk, cgTol, maxIter, zeros(size(b))), ...
                        @() addSchwarz(A, b, Jk, cgTol, maxIter, zeros(size(b)), omega), ...
                        @() addSchwarzPCG(A, b, Jk, cgTol, maxIter)};
                % The same iterative methods stopped after one iteration, for
                % their setup times (splitSetup)
                firstRuns = {[], ...
                             @() icholPcg(A, b, cgTol, 1), ...
                             [], ...
                             @() multSchwarz(A, b, Jk, cgTol, 1, zeros(size(b))), ...
                             @() addSchwarz(A, b, Jk, cgTol, 1, zeros(size(b)), omega), ...
                             @() addSchwarzPCG(A, b, Jk, cgTol, 1)};
                for q = 1:nMethods
                    tag = methodTags{q};
                    denseGB = 16*numel(Gamma)^2/2^30;    % substructuring's dense S and its copy
                    if strcmp(tag, 'Substructuring') && ~substructuringCG && denseGB > maxDenseGB
                        % It would not fit, so it is skipped and its columns stay empty
                        missing{q} = 'skipped';
                        notes{end + 1} = sprintf(['Substructuring skipped: its dense S would ' ...
                                                  'need about %.0f GB (maxDenseGB = %g)'], ...
                                                 denseGB, maxDenseGB); %#ok<SAGROW>
                        continue
                    end
                    resetMem();
                    try
                        [out, tRun] = timeRuns(runs{q}, nOut(q), nRepeats);
                        flag = 0;
                        if flagOut(q) > 0
                            flag = out{flagOut(q)};
                        end
                        iters = NaN;
                        if itersOut(q) > 0
                            iters = out{itersOut(q)};
                        end
                        [relErr, relRes, status, absRes] = assessSolution(out{1}, uRef, A, b, ...
                                                                          cgTol, flag);
                        res(t, col.(['time_' tag])) = tRun;
                        if q == 1
                            % A\b: its residual is about the smallest any method can reach
                            res(t, [col.relres_direct, col.absres_direct]) = [relRes, absRes];
                            if relRes > cgTol
                                notes{end + 1} = sprintf(['A\\b''s own relative residual, %.1e, ' ...
                                    'is above the tolerance (round-off)'], relRes); %#ok<SAGROW>
                            end
                        else
                            res(t, [col.(['err_' tag]), col.(['relres_' tag]), ...
                                    col.(['status_' tag]), col.(['absres_' tag])]) = ...
                                [relErr, relRes, status, absRes];
                            if itersOut(q) > 0
                                res(t, col.(['iters_' tag])) = iters;
                            end
                            if flagOut(q) > 0
                                res(t, col.(['flag_' tag])) = flag;
                            end
                            if flag ~= 0
                                notes{end + 1} = sprintf('%s stopped with flag %d after %d iterations', ...
                                                         methodLabels{q}, flag, iters); %#ok<SAGROW>
                            elseif status ~= 1
                                notes{end + 1} = sprintf(['%s did not reach the tolerance: ' ...
                                                          'relative residual %.1e'], ...
                                                         methodLabels{q}, relRes); %#ok<SAGROW>
                            end
                            if ~plotted && status ~= -1
                                sol{q} = out{1};
                            end
                        end
                    catch err
                        if q > 1
                            res(t, col.(['status_' tag])) = -1;
                        end
                        notes{end + 1} = sprintf('%s failed: %s', methodLabels{q}, err.message); %#ok<SAGROW>
                    end
                    res(t, col.(['mem_' tag])) = memPeak();
                    clear out

                    % Setup and time per iteration, from the run stopped after
                    % one iteration (not part of the peak memory above)
                    if splitSetup && ~isempty(firstRuns{q}) && isfinite(res(t, col.(['time_' tag])))
                        res(t, [col.(['setup_' tag]), col.(['periter_' tag])]) = ...
                            splitTime(firstRuns{q}, nOut(q), nRepeats, res(t, col.(['time_' tag])), ...
                                      res(t, col.(['iters_' tag])));
                    end
                end
                clear runs firstRuns
                maxNumCompThreads(allCompThreads);   % all cores again, for the plots and the next case
            end

            fprintf(rowFmt, p, poolSize, ...
                    res(t, [col.time_direct, col.iters_pcg, col.time_pcg, col.iters_Substructuring, ...
                            col.time_Substructuring, col.iters_multSchwarz, col.time_multSchwarz, ...
                            col.iters_addSchwarz, col.time_addSchwarz, col.iters_ASpcg, col.time_ASpcg]), ...
                    max(res(t, memCols)), char(datetime('now', 'Format', 'HH:mm')));
            if ~isempty(notes)
                fprintf('   %s\n', notes{:});
            end

            % Save the results so far before going on. A failed save is
            % reported but doesn't stop the run.
            results = checkpoint(csvFile, saveCSV, domainCol, res, colNames, t);

            % This case's solutions, once (on the first worker count): their
            % errors and residuals in the stats file, and a plot of the source,
            % the A\b solution and each method's error
            if built && ~plotted && ~isempty(uRef)
                plotted = true;
                appendText(statsFile, solutionStats(sol, uRef, methodLabels, methodTags, ...
                                                    res(t, :), col, name, k, n, m, p, ...
                                                    cellfun(@numel, Jk), missing));
                if visualize
                    saveDrawing(@(fig) plotFields(fig, b, uRef, sol, gridInds, methodLabels, ...
                                                  geom, name, n, m, missing), ...
                                sprintf('n%03d_%dx%d_solution', n, nRows, nCols), ...
                                [50, 50, 1900, 900], plotDir, plotFormats);
                end
            end
            clear sol

            % Copy this row's new and changed files (CSV, logs, plots) to MATLAB Drive
            copyToDrive(runDir, driveDir);
        end

        % The summary plots, redrawn with this case's rows
        if makePlots && t > 0
            pBase = workerList(1);
            nPanelRows = numel(unique(results.n(~isnan(results.N))));
            saveDrawing(@(fig) drawSubdomainSummary(fig, results, pBase, memBudgetGB), ...
                        'summary_subdomains', [50, 50, 1900, 100 + 330*nPanelRows], plotDir, ...
                        plotFormats);
            saveDrawing(@(fig) drawResidualSummary(fig, results(results.workers == pBase, :), cgTol), ...
                        'summary_residuals', [50, 50, 1450, 100 + 330*nPanelRows], plotDir, ...
                        plotFormats);
            saveDrawing(@(fig) drawBestK(fig, results, n), ...
                        sprintf('best_k_n%03d', n), [50, 50, 1700, 900], plotDir, plotFormats);
            saveDrawing(@(fig) drawSetupIterations(fig, results, n, pBase), ...
                        sprintf('setup_iterations_n%03d', n), [50, 50, 1900, 850], plotDir, ...
                        plotFormats);
            saveDrawing(@(fig) drawIterationsByN(fig, results, pBase), ...
                        'iterations_vs_k', [50, 50, 1500, 900], plotDir, plotFormats);
            saveDrawing(@(fig) drawSpeedups(fig, results, n, pBase, layouts), ...
                        sprintf('speedup_n%03d', n), [50, 50, 1700, 900], plotDir, plotFormats);
            saveDrawing(@(fig) drawWorkerTimes(fig, results, n, layouts, layoutNames), ...
                        sprintf('time_vs_workers_n%03d', n), [50, 50, 1700, 900], plotDir, ...
                        plotFormats);
            copyToDrive(runDir, driveDir);
        end
        clear A b Ik Gamma Jk gridInds uRef
    end
end

%% Final summary (the CSV and plots were already saved after every row)
if t > 0
    results = checkpoint(csvFile, saveCSV, domainCol, res, colNames, t);
    printSpeedups(results, workerList(1), methodTags);
    printBestK(results, methodTags);
end
if saveCSV
    fprintf('\nResults are in %s\n', csvFile);
end
if makePlots || visualize
    fprintf('Figures are in %s\n', plotDir);
end
fprintf('Each case''s errors against A\\b and residuals are in %s\n', statsFile);

fprintf('\nTotal time: %.2f h. All results for this run are in %s\n', toc(tAll)/3600, runDir);
if ~isempty(driveDir)
    fprintf('and in %s\n', driveDir);
end
diary off
copyToDrive(runDir, driveDir);          % the finished log

%% Local functions of this driver

function names = scalabilityColumns()
% The columns of Lap2DFixedWorkersScalingSubdomains's CSV after the shared
% ones of csvColumns (the same names, so the CSVs can be stacked):
%   k, nRows, nCols   the number of subdomains, in nRows rows and nCols
%                     columns
%   xSub, ySub        the size of each subdomain; the domain is
%                     (nCols*xSub) x (nRows*ySub)
%   c, omega          the Dirichlet value and the relaxation parameter
%                     additive Schwarz used (the case's omega_opt, or
%                     omegaFixed)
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
%   time_eigs             how long eigs took (once per case, on all cores;
%                         not part of additive Schwarz's run time)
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
    L = ichol(A, struct('type', 'ict', 'droptol', 1e-3));
    [x, flag, relres, iter] = pcg(A, b, tol, maxit, L, L', zeros(size(b)));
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

function warmUp(A, b, Ik, Gamma, Jk, tol, maxIter, omega)
% Runs every method once on a small system, so that what is slow only the
% first time (compiling each code path, the first parfor loops on a new
% pool) isn't timed.
    x = A \ b; %#ok<NASGU>
    [~, ~] = icholPcg(A, b, tol, maxIter);
    Substructuring(A, b, Ik, Gamma, true, tol, maxIter);   % both interface solves:
    Substructuring(A, b, Ik, Gamma, false);                % PCG, and S formed
    multSchwarz(A, b, Jk, tol, maxIter, zeros(size(b)));
    addSchwarz(A, b, Jk, tol, maxIter, zeros(size(b)), omega);
    [~, ~] = addSchwarzPCG(A, b, Jk, tol, maxIter);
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

function txt = solutionStats(sol, uRef, labels, tags, row, col, name, k, n, m, p, nJ, missing)
% What the solution stats file gets for one case (run on p workers, with
% overlapping subdomains of nJ unknowns): for each method, its error against
% the reference A\b in the 2-norm and in the max-norm (both relative), its
% true relative residual, its iterations and its status (1 converged, 0 not
% converged, -1 failed); missing{q} says why method q has no solution.
    txt = sprintf('\n========== %s (k = %d), n = %d, m = %d, on %d worker(s) ==========\n', ...
                  name, k, n, m, p);
    txt = [txt, sprintf(['N = %d unknowns, NC = %d interface unknowns, overlapping ' ...
                         'subdomains of %d to %d unknowns, built in %.1f s\n'], ...
                        row(col.N), row(col.NC), min(nJ), max(nJ), row(col.time_build))];
    txt = [txt, sprintf('Relative tolerance: %.3e; ||b||_2 = %.6e\n', ...
                        row(col.cgTol), row(col.bNorm))];
    txt = [txt, sprintf('%-24s %12s %12s %12s %12s %7s %7s\n', ...
                        'method', 'rel. 2-norm', 'rel. max', 'rel. resid.', ...
                        'abs. resid.', 'iters', 'status')];
    txt = [txt, sprintf('%-24s %12s %12s %12.2e %12.2e\n', labels{1}, '(reference)', '', ...
                        row(col.relres_direct), row(col.absres_direct))];
    for q = 2:numel(labels)
        if isempty(sol{q})
            txt = [txt, sprintf('%-24s %12s\n', labels{q}, missing{q})]; %#ok<AGROW>
            continue
        end
        iters = NaN;
        if isfield(col, ['iters_' tags{q}])
            iters = row(col.(['iters_' tags{q}]));
        end
        e = sol{q}(:) - uRef;
        txt = [txt, sprintf('%-24s %12.2e %12.2e %12.2e %12.2e %7d %7d\n', labels{q}, ...
                            norm(e)/norm(uRef), norm(e, Inf)/norm(uRef, Inf), ...
                            row(col.(['relres_' tags{q}])), row(col.(['absres_' tags{q}])), iters, ...
                            row(col.(['status_' tags{q}])))]; %#ok<AGROW>
    end
end

function printSpeedups(results, pBase, tags)
% Prints each case's speed-up from pBase workers to the most workers it ran
% on: each method's run time on pBase workers over its run time on the most.
    done = results(~isnan(results.N), :);
    pHigh = max(done.workers);
    short = {'A\b', 'pcg', 'Subst.', 'Mult.', 'Add.', 'AS-pcg'};
    fprintf('\nSpeed-up from %d to %d workers (the run time on %d over the run time on %d):\n', ...
            pBase, pHigh, pBase, pHigh);
    w = max(cellfun(@numel, done.domain));      % the width of the layout column
    fprintf('%5s  %-*s %3s |%s\n', 'n', w, 'layout', 'k', sprintf(' %8s', short{:}));
    cases = unique([done.n, done.nRows, done.nCols], 'rows', 'stable');
    for i = 1:size(cases, 1)
        rows = done(done.n == cases(i, 1) & done.nRows == cases(i, 2) & done.nCols == cases(i, 3), :);
        low  = rows(rows.workers == pBase, :);
        high = rows(rows.workers == pHigh, :);
        if height(low) == 0 || height(high) == 0
            continue
        end
        S = zeros(1, numel(tags));
        for q = 1:numel(tags)
            S(q) = low.(['time_' tags{q}])(1) / high.(['time_' tags{q}])(1);
        end
        fprintf('%5d  %-*s %3d |%s\n', cases(i, 1), w, rows.domain{1}, cases(i, 2)*cases(i, 3), ...
                sprintf(' %8.2f', S));
    end
end

function printBestK(results, tags)
% Prints, for each n and worker count, the fastest number of subdomains k
% of each method that uses the subdomains (substructuring, both Schwarz
% methods and AS-pcg), among its converged runs, with that run time.
    done = results(~isnan(results.N), :);
    short = {'Subst.', 'Mult.', 'Add.', 'AS-pcg'};
    compared = 3:numel(tags);
    fprintf(['\nFastest k for each n and worker count (its run time in s), among the ' ...
             'converged runs:\n']);
    fprintf('%5s %7s |%s\n', 'n', 'workers', sprintf(' %17s', short{:}));
    cases = unique([done.n, done.workers], 'rows', 'stable');
    for i = 1:size(cases, 1)
        rows = done(done.n == cases(i, 1) & done.workers == cases(i, 2), :);
        cells = repmat({'-'}, 1, numel(compared));
        for j = 1:numel(compared)
            tag = tags{compared(j)};
            tt = rows.(['time_' tag]);
            ok = rows.(['status_' tag]) == 1 & isfinite(tt);
            if any(ok)
                tt(~ok) = Inf;
                [tBest, best] = min(tt);
                cells{j} = sprintf('k = %d (%.3g)', rows.k(best), tBest);
            end
        end
        fprintf('%5d %7d |%s\n', cases(i, 1), cases(i, 2), sprintf(' %17s', cells{:}));
    end
end

function fig = hiddenFigure(varargin)
% A figure that stays hidden while the script runs (saveFigure makes its
% .fig file open visible).
    fig = figure(varargin{:}, 'Visible', 'off');
end

function saveDrawing(drawFcn, name, position, folder, formats)
% Draws drawFcn(fig) into a new hidden figure, saves it in folder as
% name.<format> and closes it. A failure is reported but doesn't stop the
% run.
    fig = [];
    try
        fig = hiddenFigure('Name', name, 'Position', position);
        drawFcn(fig);
        saveFigure(fig, folder, name, formats);
    catch err
        fprintf('   Could not save the plot %s: %s\n', name, err.message);
    end
    closeIfValid(fig);
end

function geom = layoutGeometry(nRows, nCols, xSub, ySub, overlapUnits, width)
% A layout's sizes, for the plots: nRows x nCols subdomains of xSub x ySub,
% so the domain is W x H; each subdomain reaches overlapUnits past its edges
% for the Schwarz methods; the source has the given width.
    geom = struct('nRows', nRows, 'nCols', nCols, 'xSub', xSub, 'ySub', ySub, ...
                  'W', nCols*xSub, 'H', nRows*ySub, 'overlapUnits', overlapUnits, ...
                  'width', width);
end

function drawLayouts(fig, layouts, layoutNames, domainW, domainH, overlapUnits, width)
% Every layout of the domainW x domainH domain in its own panel (see
% drawLayout).
    nT = size(layouts, 1);
    tl = tiledlayout(fig, ceil(nT/3), min(nT, 3), 'TileSpacing', 'compact', 'Padding', 'compact');
    for L = 1:nT
        geom = layoutGeometry(layouts(L, 1), layouts(L, 2), domainW/layouts(L, 2), ...
                              domainH/layouts(L, 1), overlapUnits, width);
        ax = nexttile(tl);
        drawLayout(ax, geom, sprintf('k = %d: %s', prod(layouts(L, :)), layoutNames{L}));
    end
end

function drawLayout(ax, geom, ttl)
% One layout: its subdomains, the overlapping extent of one of them (the
% subdomain above and to the right of the centre, shaded: its square
% extended past each edge, but not past the outer boundary) and the source
% (the dot at the centre, with a dotted circle at one width from it).
    hold(ax, 'on');
    row = floor(geom.nRows/2) + 1;
    col = floor(geom.nCols/2) + 1;
    x0 = max(0, (col - 1)*geom.xSub - geom.overlapUnits);
    x1 = min(geom.W, col*geom.xSub + geom.overlapUnits);
    y0 = max(0, (row - 1)*geom.ySub - geom.overlapUnits);
    y1 = min(geom.H, row*geom.ySub + geom.overlapUnits);
    shade = [0.85 0.33 0.10];
    patch(ax, [x0 x1 x1 x0], [y0 y0 y1 y1], shade, 'FaceAlpha', 0.25, 'EdgeColor', shade);
    drawEdges(ax, geom, [0.2 0.2 0.2]);
    xc = geom.W/2;
    yc = geom.H/2;
    plot(ax, xc, yc, 'k.', 'MarkerSize', 16);
    rectangle('Parent', ax, 'Position', [xc - geom.width, yc - geom.width, ...
              2*geom.width, 2*geom.width], 'Curvature', [1 1], 'EdgeColor', 'k', ...
              'LineStyle', ':');
    axis(ax, 'equal');
    axis(ax, [0, geom.W, 0, geom.H] + 0.04*max(geom.W, geom.H)*[-1, 1, -1, 1]);
    box(ax, 'on');
    title(ax, ttl, 'Interpreter', 'none');
end

function drawEdges(ax, geom, color)
% The subdomain edges and the outline of the domain, as thin lines.
    hold(ax, 'on');
    for j = 1:geom.nCols - 1
        line(ax, [j, j]*geom.xSub, [0, geom.H], 'Color', color, 'LineWidth', 0.5);
    end
    for i = 1:geom.nRows - 1
        line(ax, [0, geom.W], [i, i]*geom.ySub, 'Color', color, 'LineWidth', 0.5);
    end
    line(ax, [0, geom.W, geom.W, 0, 0], [0, 0, geom.H, geom.H, 0], 'Color', color, 'LineWidth', 1);
end

function plotFields(fig, b, uRef, sol, gridInds, labels, geom, name, n, m, missing)
% Draws one case into fig: the layout, the source (b, as c = 0), the A\b
% solution and, for each other method, log10 of its error |u - u_direct|
% (or why it has none: missing{q}), each with the subdomain edges drawn in. Large grids are shown in blocks
% of points (the mean source and solution, the largest error of each
% block), at most maxPts per side.
    maxPts = 400;
    h = 1/n;
    tl = tiledlayout(fig, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax = nexttile(tl);
    drawLayout(ax, geom, sprintf('%s: k = %d, n = %d, m = %d', name, geom.nRows*geom.nCols, n, m));

    fields = {b, uRef};
    fieldTitles = {'Source f (= b, as c = 0)', 'Solution (A\\b)'};
    for i = 1:2
        ax = nexttile(tl);
        [xs, ys, Z] = gridField(fields{i}, gridInds, h, maxPts, 'mean');
        imagesc(ax, xs, ys, Z);
        fieldAxes(ax, geom, fieldTitles{i});
    end

    % Each method's error, on one colour scale: the eight decades below the
    % largest error of any of them
    errs = cell(1, numel(labels));
    top = -Inf;
    for q = 2:numel(labels)
        if ~isempty(sol{q})
            [xs, ys, Z] = gridField(abs(sol{q}(:) - uRef), gridInds, h, maxPts, 'max');
            errs{q} = log10(max(Z, realmin));
            top = max(top, max(errs{q}(:)));
        end
    end
    for q = 2:numel(labels)
        ax = nexttile(tl);
        if isempty(errs{q})
            axis(ax, 'off');
            title(ax, sprintf('%s: %s', labels{q}, missing{q}), 'Interpreter', 'none');
            continue
        end
        imagesc(ax, xs, ys, errs{q});
        fieldAxes(ax, geom, sprintf('%s: log_{10} |u - u_{direct}|', labels{q}));
        clim(ax, [top - 8, top]);
    end
end

function fieldAxes(ax, geom, ttl)
% One field panel's axes: y upwards, equal scales, a colour bar, and the
% subdomain edges in white.
    axis(ax, 'xy');
    axis(ax, 'image');
    colorbar(ax);
    drawEdges(ax, geom, [1 1 1]);
    axis(ax, [0, geom.W, 0, geom.H]);
    title(ax, ttl);
end

function [xs, ys, Z] = gridField(v, gridInds, h, maxPts, reduce)
% v (one value per unknown) on the grid, as a matrix Z for imagesc (rows:
% y, columns: x), with the coordinates xs of its columns and ys of its
% rows. On grids with more than maxPts points per side, each square block
% of s x s points becomes one: their mean (reduce = 'mean') or their
% largest value (reduce = 'max', for values that are not negative).
    F = reshape(v(gridInds), size(gridInds));   % F(i, j) is the value at (i*h, j*h)
    [Nx, Ny] = size(F);
    s = max(1, ceil(max(Nx, Ny) / maxPts));
    if s > 1
        px = ceil(Nx/s)*s;
        py = ceil(Ny/s)*s;
        G = zeros(px, py);
        G(1:Nx, 1:Ny) = F;          % padded with zeros, which the counts leave out
        G = reshape(G, s, px/s, s, py/s);
        if strcmp(reduce, 'max')
            G = max(max(G, [], 1), [], 3);
        else
            cnt = zeros(px, py);
            cnt(1:Nx, 1:Ny) = 1;
            cnt = reshape(cnt, s, px/s, s, py/s);
            G = sum(sum(G, 1), 3) ./ sum(sum(cnt, 1), 3);
        end
        F = reshape(G, px/s, py/s);
    end
    xs = ((1:size(F, 1)) - 0.5)*s*h + 0.5*h;     % the centres of the blocks
    ys = ((1:size(F, 2)) - 0.5)*s*h + 0.5*h;
    Z = F.';
end

function drawSubdomainSummary(fig, results, pLow, memBudgetGB)
% Redraws the summary against the number of subdomains k from the rows done
% so far, one row of panels per n: the iterations of the iterative methods
% (substructuring's PCG included), the run times of the five compared
% methods on pLow workers (the first worker count) and on the most workers,
% and their peak memory on pLow workers. A\b is only the reference, not a
% compared method.
    clf(fig);
    done = results(~isnan(results.N), :);
    if height(done) == 0
        return
    end
    nValues = unique(done.n)';
    pHigh = max(done.workers);
    [tags, labels, colors, markers] = methodStyle();
    iterative = [2, 3, 4, 5, 6];        % pcg, substructuring, the two Schwarz methods, AS-pcg
    if ~any(done.iters_Substructuring > 0)
        iterative(iterative == 3) = [];  % S formed and solved directly: no iterations
    end
    compared = 2:numel(tags);
    tl = tiledlayout(fig, numel(nValues), 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    for n = nValues
        low  = sortedRows(done, done.n == n & done.workers == pLow, 'k');
        high = sortedRows(done, done.n == n & done.workers == pHigh, 'k');

        % Iterations
        ax = nexttile(tl);
        hl = methodLines(ax, low.k, low, 'iters_', tags, iterative, colors, markers);
        kAxes(ax, done.k, 'Iterations', sprintf('n = %d: iterations', n));
        statusLegend(ax, hl, labels(iterative), 'northwest');

        % Run times on the fewest workers and on the most
        ax = nexttile(tl);
        hl = methodLines(ax, low.k, low, 'time_', tags, compared, colors, markers);
        kAxes(ax, done.k, 'Time (s)', sprintf('n = %d: run time on %d worker(s)', n, pLow));
        statusLegend(ax, hl, labels(compared), 'northwest');

        ax = nexttile(tl);
        hl = methodLines(ax, high.k, high, 'time_', tags, compared, colors, markers);
        kAxes(ax, done.k, 'Time (s)', sprintf('n = %d: run time on %d workers', n, pHigh));
        statusLegend(ax, hl, labels(compared), 'northwest');

        % Peak memory of each method, with the memory budget as a dashed line
        ax = nexttile(tl);
        hl = methodLines(ax, low.k, low, 'mem_', tags, compared, colors, markers);
        yline(ax, memBudgetGB, '--', sprintf('%g GB budget', memBudgetGB), ...
              'Color', [0.5 0.5 0.5], 'LabelHorizontalAlignment', 'left');
        kAxes(ax, done.k, 'Peak memory (GB)', sprintf('n = %d: peak memory on %d worker(s)', ...
                                                       n, pLow));
        mem = memBudgetGB;
        for q = compared
            mem = [mem; low.(['mem_' tags{q}])]; %#ok<AGROW>
        end
        mem = mem(isfinite(mem) & mem > 0);
        ylim(ax, [min(mem)/1.5, max(mem)*1.5]);     % keeps the budget line in view
        statusLegend(ax, hl, labels(compared), 'northwest');
    end
end

function drawBestK(fig, results, n)
% Redraws, for the grid n, the run time against the number of subdomains k
% of each method that uses the subdomains (substructuring, both Schwarz
% methods and AS-pcg), one panel per method and one line per worker count
% (darker for more workers). On each worker count, the fastest k among the
% converged runs is ringed: the best number of subdomains for that number of
% workers. (pcg and A\b don't use the subdomains.)
    clf(fig);
    done = results(~isnan(results.N) & results.n == n, :);
    if height(done) == 0
        return
    end
    [tags, labels] = methodStyle();
    compared = 3:numel(tags);           % substructuring, the two Schwarz methods and AS-pcg
    pAll = unique(done.workers)';
    pColors = sequentialColors(numel(pAll));
    pMarkers = {'o', 's', '^', 'd', 'v', 'p'};
    pNames = arrayfun(@(p) sprintf('%d worker(s)', p), pAll, 'UniformOutput', false);
    tl = tiledlayout(fig, 2, ceil(numel(compared)/2), 'TileSpacing', 'compact', 'Padding', 'compact');
    for q = compared
        tag = tags{q};
        ax = nexttile(tl);
        hold(ax, 'on');
        hl = gobjects(1, numel(pAll));
        badX = [];
        badY = [];
        ringed = false;
        for i = 1:numel(pAll)
            rows = sortedRows(done, done.workers == pAll(i), 'k');
            tt = rows.(['time_' tag]);
            status = rows.(['status_' tag]);
            [hl(i), bx, by] = statusLine(ax, rows.k, tt, status, pColors(i, :), ...
                                         pMarkers{1 + mod(i - 1, numel(pMarkers))});
            badX = [badX; bx]; %#ok<AGROW>
            badY = [badY; by]; %#ok<AGROW>
            ok = status == 1 & isfinite(tt) & tt > 0;
            if any(ok)
                tt(~ok) = Inf;
                [tBest, best] = min(tt);
                plot(ax, rows.k(best), tBest, 'o', 'Color', [0 0 0], 'MarkerSize', 14, ...
                     'LineWidth', 1.25, 'HandleVisibility', 'off');
                ringed = true;
            end
        end
        overlayFailures(ax, badX, badY);
        kAxes(ax, done.k, 'Time (s)', sprintf('n = %d: %s', n, labels{q}));
        names = pNames;
        if ringed
            hl(end + 1) = plot(ax, NaN, NaN, 'o', 'Color', [0 0 0], 'MarkerSize', 14, ...
                               'LineWidth', 1.25); %#ok<AGROW>
            names{end + 1} = 'fastest k'; %#ok<AGROW>
        end
        statusLegend(ax, hl, names, 'best');
    end
end

function drawSetupIterations(fig, results, n, pLow)
% Redraws, for the grid n, the run time against the number of subdomains k
% of both Schwarz methods and AS-pcg, split into its setup and its
% iterations (iters x the time per iteration; see splitTime), on pLow
% workers (top row) and on the most workers (bottom row). Where the run time
% falls as k grows, the cheaper factorizations of smaller subdomains win;
% where it rises, the extra iterations do. (pcg's split is in the CSV: its
% setup is ichol, which doesn't depend on the subdomains.)
    clf(fig);
    done = results(~isnan(results.N) & results.n == n, :);
    if height(done) == 0
        return
    end
    [tags, labels, colors, markers] = methodStyle();
    iterative = [4, 5, 6];              % the two Schwarz methods and AS-pcg
    pRows = unique([pLow, max(done.workers)]);
    tl = tiledlayout(fig, numel(pRows), numel(iterative), 'TileSpacing', 'compact', ...
                     'Padding', 'compact');
    for p = pRows
        rows = sortedRows(done, done.workers == p, 'k');
        for q = iterative
            tag = tags{q};
            ax = nexttile(tl);
            hold(ax, 'on');
            status = rows.(['status_' tag]);
            setupT = rows.(['setup_' tag]);
            iterT = rows.(['periter_' tag]) .* rows.(['iters_' tag]);
            setupT(~(setupT > 0)) = NaN;          % log axes
            iterT(~(iterT > 0)) = NaN;
            [h1, badX, badY] = statusLine(ax, rows.k, rows.(['time_' tag]), status, ...
                                          colors(q, :), markers{q});
            h2 = plot(ax, rows.k, setupT, 's-', 'Color', [0.45 0.45 0.45]);
            h3 = plot(ax, rows.k, iterT, 'v-', 'Color', [0.10 0.10 0.10]);
            overlayFailures(ax, badX, badY);
            kAxes(ax, done.k, 'Time (s)', sprintf('n = %d, %d worker(s): %s', n, p, labels{q}));
            statusLegend(ax, [h1, h2, h3], {'run time', 'setup', 'iterations'}, 'best');
        end
    end
end

function drawIterationsByN(fig, results, pLow)
% Redraws each iterative method's iterations against the number of
% subdomains k, one panel per method and one line per n (darker for larger
% n), from the rows on pLow workers (the iterations don't depend on the
% number of workers).
    clf(fig);
    done = results(~isnan(results.N) & results.workers == pLow, :);
    if height(done) == 0
        return
    end
    [tags, labels] = methodStyle();
    iterative = [2, 3, 4, 5, 6];        % pcg, substructuring, the two Schwarz methods, AS-pcg
    if ~any(done.iters_Substructuring > 0)
        iterative(iterative == 3) = [];  % S formed and solved directly: no iterations
    end
    nValues = unique(done.n)';
    nColors = sequentialColors(numel(nValues));
    nMarkers = {'o', 's', '^', 'd', 'v', 'p'};
    nNames = arrayfun(@(v) sprintf('n = %d', v), nValues, 'UniformOutput', false);
    tl = tiledlayout(fig, 2, ceil(numel(iterative)/2), 'TileSpacing', 'compact', ...
                     'Padding', 'compact');
    for q = iterative
        ax = nexttile(tl);
        hold(ax, 'on');
        hl = gobjects(1, numel(nValues));
        badX = [];
        badY = [];
        for i = 1:numel(nValues)
            rows = sortedRows(done, done.n == nValues(i), 'k');
            [hl(i), bx, by] = statusLine(ax, rows.k, rows.(['iters_' tags{q}]), ...
                                         rows.(['status_' tags{q}]), nColors(i, :), ...
                                         nMarkers{1 + mod(i - 1, 6)});
            badX = [badX; bx]; %#ok<AGROW>
            badY = [badY; by]; %#ok<AGROW>
        end
        overlayFailures(ax, badX, badY);
        kAxes(ax, done.k, 'Iterations', sprintf('%s: iterations', labels{q}));
        statusLegend(ax, hl, nNames, 'northwest');
    end
end

function drawSpeedups(fig, results, n, pBase, layouts)
% Redraws, for the grid n, each compared method's speed-up against the
% number of workers p (its run time on pBase workers over its run time on
% p), one panel per method and one line per layout (darker for more
% subdomains), with the ideal speed-up p/pBase dotted. A speed-up is marked
% unsuccessful (red X) where either of its two runs didn't converge.
    clf(fig);
    done = results(~isnan(results.N) & results.n == n, :);
    if height(done) == 0
        return
    end
    [tags, labels] = methodStyle();
    compared = 2:numel(tags);
    nL = size(layouts, 1);
    layoutColors = sequentialColors(nL);
    layoutMarkers = {'o', 's', '^', 'd', 'v', 'p'};
    pAll = unique(done.workers)';
    tl = tiledlayout(fig, 2, ceil(numel(compared)/2), 'TileSpacing', 'compact', 'Padding', 'compact');
    for q = compared
        tag = tags{q};
        ax = nexttile(tl);
        hold(ax, 'on');
        hl = plot(ax, pAll, pAll/pBase, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.25);
        names = {'ideal'};
        smallest = 1;
        badX = [];
        badY = [];
        for L = 1:nL
            rows = sortedRows(done, done.nRows == layouts(L, 1) & done.nCols == layouts(L, 2), ...
                              'workers');
            atBase = find(rows.workers == pBase, 1);
            if isempty(atBase) || ~isfinite(rows.(['time_' tag])(atBase))
                continue
            end
            S = rows.(['time_' tag])(atBase) ./ rows.(['time_' tag]);
            status = rows.(['status_' tag]);
            if status(atBase) ~= 1
                status(isfinite(status)) = 0;     % its base run didn't converge
            end
            [hL, bx, by] = statusLine(ax, rows.workers, S, status, layoutColors(L, :), ...
                                      layoutMarkers{1 + mod(L - 1, 6)});
            hl(end + 1) = hL; %#ok<AGROW>
            badX = [badX; bx]; %#ok<AGROW>
            badY = [badY; by]; %#ok<AGROW>
            names{end + 1} = sprintf('k = %d (%dx%d)', prod(layouts(L, :)), layouts(L, 1), ...
                                     layouts(L, 2)); %#ok<AGROW>
            smallest = min([smallest; S(isfinite(S) & S > 0)]);
        end
        overlayFailures(ax, badX, badY);
        workerAxes(ax, pAll, 'Speed-up', sprintf('n = %d: %s', n, labels{q}));
        ylim(ax, [smallest/1.5, 1.5*max(pAll)/pBase]);
        statusLegend(ax, hl, names, 'northwest');
    end
end

function drawWorkerTimes(fig, results, n, layouts, layoutNames)
% Redraws, for the grid n, each layout's run times against the number of
% workers, one panel per layout and one line per compared method.
    clf(fig);
    done = results(~isnan(results.N) & results.n == n, :);
    if height(done) == 0
        return
    end
    [tags, labels, colors, markers] = methodStyle();
    compared = 2:numel(tags);
    pAll = unique(done.workers)';
    nL = size(layouts, 1);
    tl = tiledlayout(fig, ceil(nL/3), min(nL, 3), 'TileSpacing', 'compact', 'Padding', 'compact');
    for L = 1:nL
        ax = nexttile(tl);
        rows = sortedRows(done, done.nRows == layouts(L, 1) & done.nCols == layouts(L, 2), ...
                          'workers');
        ttl = sprintf('n = %d: %s (k = %d)', n, layoutNames{L}, prod(layouts(L, :)));
        if height(rows) == 0
            axis(ax, 'off');
            title(ax, [ttl ', not run yet'], 'Interpreter', 'none');
            continue
        end
        hl = methodLines(ax, rows.workers, rows, 'time_', tags, compared, colors, markers);
        workerAxes(ax, pAll, 'Time (s)', ttl);
        statusLegend(ax, hl, labels(compared), 'best');
    end
end

function [h, badX, badY] = statusLine(ax, x, y, status, color, marker)
% One line in methodLines' convention, for the plots whose lines are not
% methods: converged points filled and joined by a solid line; unsuccessful
% finite points (status 0 or -1) joined to their neighbours by dashed
% segments and returned (badX, badY), for overlayFailures to mark last.
    hold(ax, 'on');
    x = x(:);
    y = y(:);
    status = status(:);
    valid = isfinite(x) & x > 0 & isfinite(y) & y > 0;
    good = valid & status == 1;
    bad = valid & (status == 0 | status == -1);
    yGood = y;
    yGood(~good) = NaN;
    h = plot(ax, x, yGood, [marker '-'], 'Color', color, 'MarkerFaceColor', color);
    for j = 1:numel(x) - 1
        if (good(j) || bad(j)) && (good(j + 1) || bad(j + 1)) && (bad(j) || bad(j + 1))
            plot(ax, x(j:j + 1), y(j:j + 1), '--', 'Color', color, 'HandleVisibility', 'off');
        end
    end
    badX = x(bad);
    badY = y(bad);
end

function overlayFailures(ax, badX, badY)
% The red Xs of unsuccessful points, drawn last so that no line covers them
% (as methodLines does; statusLegend finds them by their tag).
    if ~isempty(badX)
        plot(ax, badX, badY, 'x', 'Color', [0.85 0.10 0.10], ...
             'MarkerSize', 9, 'LineWidth', 1.8, 'LineStyle', 'none', ...
             'Tag', 'nonconvergedMarker', 'HandleVisibility', 'off');
    end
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

function drawResidualSummary(fig, results, tol)
% One row per mesh resolution; one panel per residual norm.
% The full direct solve is retained in the CSV as the reference only.
    clf(fig);
    done = results(~isnan(results.N), :);
    if isempty(done)
        return
    end
    nValues = unique(done.n)';
    [tags, labels, colors, markers] = methodStyle();
    compared = 2:numel(tags);
    tl = tiledlayout(fig, numel(nValues), 2, ...
                     'TileSpacing', 'compact', 'Padding', 'compact');
    for n = nValues
        rows = sortedRows(done, done.n == n, 'k');
        for absolute = [false true]
            ax = nexttile(tl);
            [hl, yLab] = residualPanel(ax, rows.k, rows, tags, compared, ...
                                       colors, markers, tol, absolute);
            kAxes(ax, done.k, yLab, sprintf('n = %d: %s', n, yLab));
            statusLegend(ax, hl, labels(compared), 'best');
        end
    end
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

function colors = sequentialColors(nColors)
% nColors shades of one blue, light to dark, one per layout (more
% subdomains: darker).
    light = [0.55 0.75 0.92];
    dark  = [0.03 0.19 0.42];
    s = linspace(0, 1, max(nColors, 2))';
    colors = light + s.*(dark - light);
    colors = colors(1:nColors, :);
end

function kAxes(ax, k, yLab, ttl)
% Log scales, ticks at the numbers of subdomains, grid, box and labels for
% one panel against k (as logAxes in Benchmark_Mesh, against n).
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xticks(ax, unique(k));
    xlim(ax, [min(k)/1.25, max(k)*1.25]);
    grid(ax, 'on');
    box(ax, 'on');
    xlabel(ax, 'k (number of subdomains)');
    ylabel(ax, yLab);
    title(ax, ttl, 'Interpreter', 'none');
end

function workerAxes(ax, p, yLab, ttl)
% Log scales, ticks at the worker counts, grid, box and labels for one panel
% against the number of workers.
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xticks(ax, unique(p));
    xlim(ax, [min(p)/1.2, max(p)*1.2]);
    grid(ax, 'on');
    box(ax, 'on');
    xlabel(ax, 'Workers (cores)');
    ylabel(ax, yLab);
    title(ax, ttl, 'Interpreter', 'none');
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