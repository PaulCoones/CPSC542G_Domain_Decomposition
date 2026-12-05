%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%    AI ACKNOWLEDGEMENT     %%%
%%%    ------------------     %%%
%%%  CREATED IN PART THROUGH  %%%
%%%    THE COMBINED USE OF    %%%
%%%    CLAUDE AND CHATGPT     %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Lap2DWeakParallelScaling.m
% Adapted from Lap2DFixedWorkersScalingSubdomains.m.
% Weak scaling: fixed 2 x 2 subdomains and fixed physical overlap, with
% Square global domains: k = 4*p subdomains for p = 1, 4, 9, 16 thread workers.
% For each n, N/p is approximately constant (boundary nodes are excluded).
% Solver times include setup, exclude pool startup, assembly, reference
% A\b, residual verification, and plotting. A\b uses all available threads
% as a reference only, not as a scaling comparator.
% Additive Schwarz runs at each case's theoretical optimum omega
% (useOmegaOpt). It is the Richardson iteration u <- u + omega*B*(b - A*u),
% B = sum_k R_k'*inv(A(Jk,Jk))*R_k, so each sweep multiplies the error by
% I - omega*P, P = B*A, whose eigenvalues lie in [lambdaMin, lambdaMax];
% max|1 - omega*lambda| is smallest at omega_opt = 2/(lambdaMin + lambdaMax).
% eigs estimates lambdaMin and lambdaMax once per case, on all threads,
% after the reference A\b (excluded from the solver times; recorded as
% time_eigs). Where four subdomains meet, lambdaMax = 4, so omega_opt is
% just below 0.5 on every layout here. omegaFixed is used instead when
% useOmegaOpt is false or eigs fails. The serial baselines use their case's
% omega.
%
% For each method and fixed n, let Tbase = T(1,N1,k1), and Tp be the
% measured time on p workers for the enlarged problem (Np,kp).
%   weakEff          = Tbase/Tp
%   scaledSpeedup    = p*Tbase/Tp (nominal constant workload per worker)
%   workScaledSpeedup= (Np/N1)*Tbase/Tp (unknown-count adjusted)
%   workScaledEff    = workScaledSpeedup/p
% Optional same-problem one-worker baselines (default off) also measure
%   speedup          = T(1,Np,kp)/Tp
%   parallelEff      = speedup/p
% These last two are fixed-problem speedup/efficiency along the weak-scaling
% path; they are NOT the same as scaled speedup/weak efficiency.
% Metrics are NaN unless both relevant solves met the residual tolerance.
% Failed/skipped solves are preserved in the CSV, not treated as speedups.
% Each row is checkpointed after the primary solve and after each available
% serial baseline. A one-worker thread pool is used for baseline consistency.
% No automatic fallback to fewer workers: a pool mismatch stops the run.
% Dependencies (same as original driver): Lap2D_kRectangles, Substructuring,
% multSchwarz, addSchwarz, GaussSource, Parallel Computing Toolbox (R2022b+).
% Substructuring solves its interface system by PCG without forming S
% (substructuringCG = true, the default; its iterations go in
% iters_Substructuring) or forms S and solves it directly (false).
% Figures are hidden and saved as PNG/FIG. Linux process peak RSS is measured.

clear; clc;

%% Settings
runName      = 'final_fixed_workload_scaling_study';  % names this run's folder and files,
                                     % e.g. 'Nov_30_Overnight_Scalability_Test'
addTimestamp = true;       % add the date and time (to the minute) to the folder name, so no
                           % run overwrites another; false: a folder of the same name is
                           % reused, its CSV and plots are overwritten and its logs are added to

% The layouts, in the order they run: [rows, columns] of subdomains, each
% xSub x ySub, so a domain is (columns*xSub) x (rows*ySub)
layouts     = [2 2
               4 4
               6 6
               8 8];
workerList  = [1 4 9 16];      % matched to layout rows; k = 4*p
layoutNames = {'2x2 squares', '4x4 squares', '6x6 squares', '8x8 squares'};
layoutMaxN  = [128 128 128 128];
xSub = 2;                  % subdomain width and height (whole numbers)
ySub = 2;

nList      = [64 128];   % the grids (h = 1/n): every layout at the first n, then the next
overlap    = 0.25;         % m = overlap*n grid layers, as Lap2DTDriver's study 1

peak  = 1;                 % the Gaussian source, at the centre of each domain
width = 1;
c            = 0;          % Dirichlet value on the outer boundary
cgTol        = 1e-8;      % tolerance for pcg, AS-pcg and the Schwarz iterations
maxIter      = 3000;      % common iteration budget; large AS runs may reach this limit
useOmegaOpt  = true;       % true: additive Schwarz at each case's theoretical optimum omega,
                           % 2/(lambda_min + lambda_max) from eigs; false: omegaFixed on every case
omegaFixed   = 0.45;       % used when useOmegaOpt is false (or eigs fails); any omega below 0.5
                           % converges on every layout here (lambda_max = 4)
substructuringCG = true;   % substructuring: true solves its interface system by PCG without
                           % forming S (its iterations go in iters_Substructuring); false
                           % forms S and solves it directly
nRepeats     = 3;          % timed runs per method; the fastest is kept
measureSerialBaselines = false; % false: weak metrics only, much faster
quickTest    = false;      % true: n = 8, p = 1, 4
saveCSV      = true;       % write the results table to runName.csv after every case
makePlots    = true;       % plot scaling metrics, workload, time, iterations, memory, residuals
memBudgetGB  = 29;         % memory budget, drawn on the memory plot
maxDenseGB   = 20;         % substructuring is skipped (its columns left empty) when its dense
                           % S and the copy its solve makes would need more than this:
                           % 16*NC^2 bytes, so for NC above about 36,000
                           % (only when substructuringCG is false, as S is then formed)
visualize    = false;      % optional per-case field plots; summary plots remain on
plotFormats  = {'png', 'fig'};   % file types each figure is saved as
localRoot    = '';         % local folder for each run's results; '' = 'DD results' in the current folder
resultsRoot  = '';         % MATLAB Drive folder they are copied to; '' = 'DD results' in your MATLAB Drive

if quickTest
    nList = 8;
    keep = workerList <= 4;
    workerList = workerList(keep);
    layouts = layouts(keep, :);
    layoutNames = layoutNames(keep);
    layoutMaxN = layoutMaxN(keep);
end
assert(size(layouts, 2) == 2 && numel(layoutNames) == size(layouts, 1) && ...
       numel(layoutMaxN) == size(layouts, 1), ['layouts needs two columns (rows, columns), ' ...
       'and layoutNames and layoutMaxN one entry per layout.']);
assert(all(mod(overlap*nList, 1) == 0), 'overlap*n must be a whole number for every n.');
assert(numel(workerList) == size(layouts, 1) && workerList(1) == 1 && ...
       all(diff(workerList) > 0) && all(prod(layouts, 2)' == 4*workerList), ...
       'Use increasing worker counts starting at 1, with exactly four subdomains per worker.');
assert(all(layouts(:,1) == layouts(:,2)) && xSub == ySub, ...
       'Use square layouts and square subdomains.');
assert(all(nList <= layoutMaxN(1)), 'The one-worker layout must run at every n.');
assert(nRepeats >= 1 && mod(nRepeats,1) == 0, 'nRepeats must be a positive integer.');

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


%% Thread setup (outside timed solver calls)
assert(~isempty(ver('parallel')), 'Parallel Computing Toolbox is required.');
maxNumCompThreads('automatic');
allCompThreads = maxNumCompThreads;
fprintf('Available computational threads: %d\n', allCompThreads);
fprintf('Worker counts: %s; four subdomains per worker.\n', mat2str(workerList));
fprintf('Same-problem serial baselines enabled: %d\n', measureSerialBaselines);
fprintf('Pool startup and warm-up are excluded from solver times.\n');
% Warm up first pool before measuring memory. Other newly created pools are
% warmed using the same small system, outside the timers.
[A0, b0, Ik0, Gamma0, Jk0] = Lap2D_kRectangles(xSub, ySub, 4, 4, ...
                                               GaussSource(2, 2, peak, width), c, 1, 2);
configurePool(1, A0, b0, Ik0, Gamma0, Jk0, cgTol, maxIter, omegaFixed);
maxNumCompThreads(allCompThreads);
[~, ~] = schwarzSpectrum(A0, Jk0);   % eigs' first call, outside every timer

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
    saveDrawing(@(fig) drawLayouts(fig, layouts, layoutNames, xSub, ySub, overlap, width), ...
                'layouts', [50, 50, 1500, 100 + 300*ceil(size(layouts, 1)/3)], plotDir, ...
                plotFormats);
end

%% Run the study
nLayouts  = size(layouts, 1);
nCases    = sum(sum(nList(:)' <= layoutMaxN(:)));   % the cases run: each layout up to its largest n
domainCol = cell(nCases, 1);        % the CSV's 'domain' column: each case's layout
% The columns of Lap2DTDriver's, Lap2DGeometryDriver's and
% Lap2DTOverlapDriver's CSVs (see csvColumns), after the text column
% 'domain', so the CSVs can be stacked, then this driver's own
colNames = [csvColumns(), scalabilityColumns(), residualColumns(), weakScalingColumns(), ...
            omegaOptColumns(), substructuringColumns()];
col = cell2struct(num2cell(1:numel(colNames)), colNames, 2);   % col.time_pcg = that column's index
res = nan(nCases, numel(colNames));

[methodTags, methodLabels] = methodStyle();   % A\b, pcg, substructuring, mult., add., AS-pcg
nMethods = numel(methodTags);
nOut     = [1, 4, 2, 2, 2, 4];     % the outputs each method returns
flagOut  = [0, 2, 0, 0, 0, 2];     % which of them is pcg's flag (0: none)
itersOut = [0, 4, 2*substructuringCG, 2, 2, 4];   % which of them is the iteration count
                                   % (0: none; substructuring's only when it runs PCG)
memCols  = cellfun(@(tag) col.(['mem_' tag]), methodTags);

% Console table: one row per case. Each heading is centred over its
% column, and the rows use the same widths.
w      = max(cellfun(@numel, layoutNames));      % the width of the layout column
ctr    = @(s, wd) [blanks(floor((wd - numel(s))/2)), s, blanks(ceil((wd - numel(s))/2))];
rowFmt = ['%4d %-*s %3d %8d | %8.2f' repmat(' | %5d %8.2f', 1, 5) ' | %6.1f | %5s\n'];
hdr1 = [blanks(4 + 1 + w + 1 + 3 + 1 + 8) ' | ' ctr('A\b', 8) ' | ' ctr('pcg (ichol)', 14) ...
        ' | ' ctr('Subst.', 14) ' | ' ctr('Mult. Schwarz', 14) ' | ' ctr('Add. Schwarz', 14) ...
        ' | ' ctr('AS-pcg', 14) ' | ' ctr('peak', 6)];
hdr2 = [ctr('n', 4) ' ' ctr('layout', w) ' ' ctr('k', 3) ' ' ctr('N', 8) ' | ' ctr('time', 8) ...
        repmat([' | ' ctr('iters', 5) ' ' ctr('time', 8)], 1, 5) ' | ' ctr('GB', 6) ' | ' ctr('done', 5)];
fprintf(['\nA\\b on %d threads; compared solvers on the requested p threads. ' ...
         'Times in seconds (setup included), fastest of %d runs.\n' ...
         'Each primary row is followed by optional same-problem serial timings. Started at %s\n\n'], ...
         allCompThreads, nRepeats, char(datetime('now', 'Format', 'HH:mm')));
fprintf('%s\n%s\n%s\n', hdr1, hdr2, repmat('-', 1, numel(hdr2)));

t = 0;                     % cases done
for n = nList
    m = overlap*n;
    h = 1/n;
    for L = 1:nLayouts
        if n > layoutMaxN(L)
            fprintf('%4d %-*s    (not run: above its largest n, %d)\n', n, w, layoutNames{L}, ...
                    layoutMaxN(L));
            continue
        end
        nThreads = workerList(L);
        nWorkers = configurePool(nThreads, A0, b0, Ik0, Gamma0, Jk0, cgTol, maxIter, omegaFixed);
        maxNumCompThreads(allCompThreads);  % untimed assembly/reference
        fprintf('\nWeak scaling case: n = %d, p = %d, k = %d\n', n, nThreads, prod(layouts(L,:)));
        t = t + 1;
        nRows = layouts(L, 1);
        nCols = layouts(L, 2);
        k = nRows*nCols;
        name = layoutNames{L};
        geom = layoutGeometry(nRows, nCols, xSub, ySub, overlap, width);
        sourceFcn = GaussSource(geom.W/2, geom.H/2, peak, width);   % at the domain's centre
        notes = {};
        built = false;
        uRef = [];
        sol = cell(1, nMethods);        % the solutions, kept for the plots
        missing = repmat({'failed'}, 1, nMethods);   % what the plots say of a method with no solution
        domainCol{t} = name;
        % study 6: weak scaling, fixed local subdomain size, m = overlap*n;
        % x1, y1, x2, y2 and a (a T-shape's sizes) stay empty
        res(t, [col.n, col.m, col.h, col.study]) = [n, m, h, 6];
        res(t, col.cgTol) = cgTol;
        res(t, col.cg_Substructuring) = substructuringCG;
        omega = omegaFixed;        % until this case's omega_opt is known (below)
        res(t, [col.k, col.nRows, col.nCols, col.xSub, col.ySub, col.c, col.omega, ...
                col.workers, col.poolWorkers]) = [k, nRows, nCols, xSub, ySub, c, omega, ...
                                                  nThreads, nWorkers];
        res(t, col.subdomainsPerWorker) = k/nThreads;

        % Build the system and the overlapping subdomains, on all cores
        resetMem();
        tBuild = tic;
        try
            [A, b, Ik, Gamma, Jk, gridInds] = Lap2D_kRectangles(xSub, ySub, k, n, sourceFcn, ...
                                                                c, m, nRows);
            built = true;
            res(t, col.unknownsPerWorker) = size(A,1)/nThreads;
            res(t, col.localUnknownsPerWorker) = sum(cellfun(@numel,Jk))/nThreads;
            res(t, [col.N, col.NC, col.time_build]) = [size(A, 1), numel(Gamma), toc(tBuild)];
        catch err
            notes{end + 1} = sprintf('Lap2D_kRectangles failed: %s', err.message); %#ok<SAGROW>
        end
        res(t, col.mem_build) = memPeak();

        if built
            res(t, col.bNorm) = norm(b, 2);
            % Reference: a direct solve of the whole system, on all cores;
            % every error is against it
            resetMem();
            try
                [out, tDirect] = timeRuns(@() A \ b, 1, nRepeats);
                uRef = out{1};
                [~, relRes, ~, absRes] = assessSolution(uRef, [], A, b, cgTol, 0);
                res(t, [col.time_direct, col.relres_direct, col.absres_direct]) = ...
                    [tDirect, relRes, absRes];
                if relRes > cgTol
                    notes{end + 1} = sprintf(['A\\b''s own relative residual, %.1e, is above ' ...
                                              'the tolerance (round-off)'], relRes); %#ok<SAGROW>
                end
            catch err
                notes{end + 1} = sprintf('A\\b failed, so there are no errors: %s', ...
                                         err.message); %#ok<SAGROW>
            end
            res(t, col.mem_direct) = memPeak();
            clear out

            % Additive Schwarz's omega: this case's theoretical optimum
            % 2/(lambdaMin + lambdaMax), from the extreme eigenvalues of P = B*A
            % (eigs, on all threads, outside every solver timer), or omegaFixed
            try
                tEig = tic;
                [lambdaMin, lambdaMax, eigFlag] = schwarzSpectrum(A, Jk);
                res(t, [col.lambdaMin, col.lambdaMax, col.omegaOpt, col.time_eigs]) = ...
                    [lambdaMin, lambdaMax, 2/(lambdaMin + lambdaMax), toc(tEig)];
                if eigFlag ~= 0
                    notes{end + 1} = ['eigs did not reach its tolerance, so omega_opt may ' ...
                                      'be inexact']; %#ok<SAGROW>
                end
            catch err
                notes{end + 1} = sprintf('eigs failed, so omega_opt is unknown: %s', ...
                                         err.message); %#ok<SAGROW>
            end
            if useOmegaOpt
                if isfinite(res(t, col.omegaOpt))
                    omega = res(t, col.omegaOpt);
                else
                    notes{end + 1} = sprintf('additive Schwarz uses omegaFixed = %g instead', ...
                                             omegaFixed); %#ok<SAGROW>
                end
            end
            res(t, col.omega) = omega;
            if isfinite(res(t, col.lambdaMax)) && omega >= 2/res(t, col.lambdaMax)
                notes{end + 1} = sprintf(['omega = %g is not below 2/lambda_max = %.3g, so ' ...
                                          'additive Schwarz will not converge'], omega, ...
                                         2/res(t, col.lambdaMax)); %#ok<SAGROW>
            end
            fprintf(['   lambda_min(P) = %.4g, lambda_max(P) = %.4g (eigs: %.1f s), so ' ...
                     'omega_opt = %.4g; additive Schwarz uses omega = %.4g\n'], ...
                    res(t, [col.lambdaMin, col.lambdaMax, col.time_eigs, col.omegaOpt]), omega);

            % The other methods on nThreads computational threads (and the
            % pool of nThreads workers)
            maxNumCompThreads(nThreads);
            runs = {[], ...                                   % A\b: done above
                    @() icholPcg(A, b, cgTol, maxIter), ...
                    @() Substructuring(A, b, Ik, Gamma, substructuringCG, cgTol, maxIter), ...
                    @() multSchwarz(A, b, Jk, cgTol, maxIter, zeros(size(b))), ...
                    @() addSchwarz(A, b, Jk, cgTol, maxIter, zeros(size(b)), omega), ...
                    @() asPcg(A, b, Jk, cgTol, maxIter)};
            for q = 2:nMethods
                tag = methodTags{q};
                denseGB = 16*numel(Gamma)^2/2^30;    % substructuring's dense S and its copy
                if strcmp(tag, 'Substructuring') && ~substructuringCG && denseGB > maxDenseGB
                    % It would not fit, so it is skipped and its columns stay empty
                    missing{q} = 'skipped';
                    notes{end + 1} = sprintf(['Substructuring skipped: its dense S would need ' ...
                                              'about %.0f GB (maxDenseGB = %g)'], denseGB, ...
                                             maxDenseGB); %#ok<SAGROW>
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
                    [relErr, relRes, status, absRes] = assessSolution(out{1}, uRef, A, b, cgTol, flag);
                    res(t, [col.(['time_' tag]), col.(['err_' tag]), col.(['relres_' tag]), ...
                            col.(['status_' tag]), col.(['absres_' tag])]) = ...
                        [tRun, relErr, relRes, status, absRes];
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
                        notes{end + 1} = sprintf(['%s did not reach the tolerance: relative ' ...
                                                  'residual %.1e'], methodLabels{q}, relRes); %#ok<SAGROW>
                    end
                    if status ~= -1
                        sol{q} = out{1};
                    end
                catch err
                    res(t, col.(['status_' tag])) = -1;
                    notes{end + 1} = sprintf('%s failed: %s', methodLabels{q}, err.message); %#ok<SAGROW>
                end
                res(t, col.(['mem_' tag])) = memPeak();
                clear out
            end
            clear runs
            maxNumCompThreads(allCompThreads);   % all cores again, for the plots and the next case
        end

        fprintf(rowFmt, n, w, name, k, res(t, col.N), ...
                res(t, [col.time_direct, col.iters_pcg, col.time_pcg, col.iters_Substructuring, ...
                        col.time_Substructuring, col.iters_multSchwarz, col.time_multSchwarz, ...
                        col.iters_addSchwarz, col.time_addSchwarz, col.iters_ASpcg, col.time_ASpcg]), ...
                max(res(t, memCols)), char(datetime('now', 'Format', 'HH:mm')));
        if ~isempty(notes)
            fprintf('   %s\n', notes{:});
        end

        % Save the results so far before going on to the next case. A failed
        % save is reported but doesn't stop the run.
        res = updateScalingMetrics(res, t, col, methodTags);
        results = checkpoint(csvFile, saveCSV, domainCol, res, colNames, t);

        % This case's solutions: their errors and residuals in the stats
        % file, and a plot of the source, the A\b solution and each method's
        % error; then the summary plot, redrawn with this case
        if built && ~isempty(uRef)
            appendText(statsFile, solutionStats(sol, uRef, methodLabels, methodTags, res(t, :), ...
                                                col, name, k, n, m, nThreads, cellfun(@numel, Jk), ...
                                                missing));
            if visualize
                saveDrawing(@(fig) plotFields(fig, b, uRef, sol, gridInds, methodLabels, geom, ...
                                              name, n, m, missing), ...
                            sprintf('n%03d_%dx%d_solution', n, nRows, nCols), ...
                            [50, 50, 1900, 900], plotDir, plotFormats);
            end
        end
        if makePlots
            saveDrawing(@(fig) drawSubdomainSummary(fig, results, memBudgetGB), ...
                        'summary_subdomains', [50, 50, 1650, 100 + 370*numel(nList)], plotDir, ...
                        plotFormats);
            saveDrawing(@(fig) drawResidualSummary(fig, results, cgTol), ...
                        'summary_residuals', [50, 50, 1450, 100 + 370*numel(nList)], plotDir, ...
                        plotFormats);
            saveDrawing(@(fig) drawScalingMetrics(fig, results, false), ...
                        'summary_weak_scaling', [50, 50, 2050, 100 + 350*numel(nList)], plotDir, plotFormats);
            saveDrawing(@(fig) drawWorkload(fig, results), ...
                        'summary_workload', [50, 50, 1200, 850], plotDir, plotFormats);
        end

        % Primary weak-scaling output is saved before extra serial work.
        copyToDrive(runDir, driveDir);
        if built && nThreads > 1 && measureSerialBaselines
            % Only measure a serial baseline for methods that converged on p
            % workers; otherwise a speedup would be undefined anyway.
            fprintf('   Measuring same-problem one-worker baselines (p = %d, k = %d) ...\n', nThreads, k);
            configurePool(1, A0, b0, Ik0, Gamma0, Jk0, cgTol, maxIter, omegaFixed);
            serialRuns = {[], ...
                    @() icholPcg(A, b, cgTol, maxIter), ...
                    @() Substructuring(A, b, Ik, Gamma, substructuringCG, cgTol, maxIter), ...
                    @() multSchwarz(A, b, Jk, cgTol, maxIter, zeros(size(b))), ...
                    @() addSchwarz(A, b, Jk, cgTol, maxIter, zeros(size(b)), omega), ...
                    @() asPcg(A, b, Jk, cgTol, maxIter)};
            for q = 2:nMethods
                tag = methodTags{q};
                if res(t, col.(['status_' tag])) ~= 1
                    continue
                end
                resetMem();
                try
                    [out, ts] = timeRuns(serialRuns{q}, nOut(q), nRepeats);
                    flag = 0;
                    if flagOut(q) > 0
                        flag = out{flagOut(q)};
                    end
                    [~, rr, st] = assessSolution(out{1}, [], A, b, cgTol, flag);
                    res(t, [col.(['serialTime_' tag]), col.(['serialStatus_' tag]), ...
                            col.(['serialRelres_' tag])]) = [ts, st, rr];
                    if itersOut(q) > 0
                        res(t, col.(['serialIters_' tag])) = out{itersOut(q)};
                    end
                    fprintf('   serial %-24s %.4g s, status %d, relres %.2e\n', methodLabels{q}, ts, st, rr);
                catch err
                    res(t, col.(['serialStatus_' tag])) = -1;
                    fprintf('   serial %s failed: %s\n', methodLabels{q}, err.message);
                end
                res(t, col.(['serialMem_' tag])) = memPeak();
                clear out
                res = updateScalingMetrics(res, t, col, methodTags);
                results = checkpoint(csvFile, saveCSV, domainCol, res, colNames, t);
            end
            clear serialRuns
            maxNumCompThreads(allCompThreads);
        end
        if makePlots && measureSerialBaselines
            saveDrawing(@(fig) drawScalingMetrics(fig, results, true), ...
                        'summary_parallel_scaling', [50, 50, 1200, 100 + 350*numel(nList)], plotDir, plotFormats);
        end

        % Copy this case's new and changed files (CSV, logs, plots) to MATLAB Drive
        copyToDrive(runDir, driveDir);
        clear A b Ik Gamma Jk gridInds uRef sol
    end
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
fprintf('Each case''s errors against A\\b and residuals are in %s\n', statsFile);

fprintf('\nTotal time: %.2f h. All results for this run are in %s\n', toc(tAll)/3600, runDir);
if ~isempty(driveDir)
    fprintf('and in %s\n', driveDir);
end
pool = gcp('nocreate');
if ~isempty(pool)
    delete(pool);
end
maxNumCompThreads('automatic');
diary off
copyToDrive(runDir, driveDir);          % the finished log

%% Local functions of this driver

function nWorkers = configurePool(p, A0, b0, Ik0, Gamma0, Jk0, tol, maxIter, omega)
% A strict p-worker pool; no silent fallback that would invalidate scaling.
    pool = gcp('nocreate');
    changed = isempty(pool) || ~isa(pool, 'parallel.ThreadPool') || pool.NumWorkers ~= p;
    if changed
        if ~isempty(pool)
            delete(pool);
        end
        % Undo a previous one-thread limit before starting a larger pool.
        maxNumCompThreads('automatic');
        pool = parpool('Threads', p);
    end
    nWorkers = pool.NumWorkers;
    assert(nWorkers == p, 'Requested %d workers, got %d.', p, nWorkers);
    maxNumCompThreads(p);
    assert(maxNumCompThreads == p, 'Could not set %d computational threads.', p);
    if changed
        warmUp(A0, b0, Ik0, Gamma0, Jk0, tol, maxIter, omega);
    end
end

function names = weakScalingColumns()
    tags = methodStyle();
    names = {'subdomainsPerWorker','unknownsPerWorker','localUnknownsPerWorker', ...
             'workRatio','relativeUnknownsPerWorker','relativeLocalUnknownsPerWorker'};
    prefixes = {'weakEff_','scaledSpeedup_','workScaledSpeedup_','workScaledEff_', ...
                'serialTime_','serialStatus_','serialRelres_','serialIters_','serialMem_', ...
                'speedup_','parallelEff_'};
    for j = 1:numel(prefixes)
        names = [names, strcat(prefixes{j}, tags(2:end))]; %#ok<AGROW>
    end
end

function res = updateScalingMetrics(res, t, col, tags)
% The first p=1 case at this mesh resolution is the weak baseline.
% The optional same-problem serial baseline is stored in this row.
    p = res(t,col.workers);
    n = res(t,col.n);
    base = find(res(1:t,col.n) == n & res(1:t,col.workers) == 1, 1, 'first');
    if isempty(base)
        return
    end
    N0 = res(base,col.N);
    Np = res(t,col.N);
    if isfinite(N0) && N0 > 0 && isfinite(Np) && Np > 0
        res(t,col.workRatio) = Np/N0;
        res(t,col.relativeUnknownsPerWorker) = (Np/p)/N0;
    end
    local0 = res(base,col.localUnknownsPerWorker);
    if isfinite(local0) && local0 > 0
        res(t,col.relativeLocalUnknownsPerWorker) = res(t,col.localUnknownsPerWorker)/local0;
    end
    for q = 2:numel(tags)
        tag = tags{q};
        tc = col.(['time_' tag]);
        sc = col.(['status_' tag]);
        Tp = res(t,tc);
        if p == 1
            % The weak baseline is also the actual same-problem baseline.
            res(t,col.(['serialTime_' tag])) = Tp;
            res(t,col.(['serialStatus_' tag])) = res(t,sc);
            res(t,col.(['serialRelres_' tag])) = res(t,col.(['relres_' tag]));
            res(t,col.(['serialMem_' tag])) = res(t,col.(['mem_' tag]));
            if isfield(col,['iters_' tag])
                res(t,col.(['serialIters_' tag])) = res(t,col.(['iters_' tag]));
            end
        end
        if res(t,sc) ~= 1 || ~isfinite(Tp) || Tp <= 0
            continue
        end
        Tbase = res(base,tc);
        if res(base,sc) == 1 && isfinite(Tbase) && Tbase > 0
            ew = Tbase/Tp;
            sw = res(t,col.workRatio)*ew;
            res(t,[col.(['weakEff_' tag]), col.(['scaledSpeedup_' tag]), ...
                   col.(['workScaledSpeedup_' tag]), col.(['workScaledEff_' tag])]) = [ew,p*ew,sw,sw/p];
        end
        Ts = res(t,col.(['serialTime_' tag]));
        if res(t,col.(['serialStatus_' tag])) == 1 && isfinite(Ts) && Ts > 0
            res(t,[col.(['speedup_' tag]), col.(['parallelEff_' tag])]) = [Ts/Tp,Ts/(p*Tp)];
        end
    end
end

function drawScalingMetrics(fig, results, sameProblem)
% Plot scaling on worker count p. Efficiency is a ratio (1 = 100%).
% Missing or unsuccessful baselines do not create spurious plotted values.
    done = results(isfinite(results.N),:);
    if isempty(done)
        return
    end
    ns = unique(done.n)';
    [tags, labels, colors, markers] = methodStyle();
    if sameProblem
        prefixes = {'speedup_','parallelEff_'};
        names = {'Same-problem speedup','Same-problem parallel efficiency'};
    else
        prefixes = {'weakEff_','scaledSpeedup_','workScaledSpeedup_','workScaledEff_'};
        names = {'Weak efficiency','Scaled speedup (p-based)', ...
                 'Scaled speedup (N-based)','Work-adjusted scaled efficiency'};
    end
    tl = tiledlayout(fig,numel(ns),numel(prefixes),'TileSpacing','compact','Padding','compact');
    for n = ns
        rows = sortedRows(done,done.n == n,'workers');
        p = rows.workers;
        for j = 1:numel(prefixes)
            ax = nexttile(tl);
            hold(ax,'on');
            hl = gobjects(1,numel(tags)-1);
            for q = 2:numel(tags)
                y = rows.([prefixes{j} tags{q}]);
                hl(q-1) = plot(ax,p,y,[markers{q} '-'],'Color',colors(q,:), ...
                               'MarkerFaceColor',colors(q,:));
            end
            if contains(lower(names{j}),'speedup')
                if strcmp(prefixes{j},'workScaledSpeedup_')
                    ideal = rows.workRatio;
                else
                    ideal = p;
                end
            elseif strcmp(prefixes{j},'workScaledEff_')
                ideal = rows.workRatio./p;
            else
                ideal = ones(size(p));
            end
            hi = plot(ax,p,ideal,'k--','LineWidth',1.1);
            set(ax,'XScale','log');
            xticks(ax,unique(p));
            xlim(ax,[min(p)/1.2,max(p)*1.2]);
            grid(ax,'on'); box(ax,'on');
            xlabel(ax,'p (workers)'); ylabel(ax,names{j});
            title(ax,sprintf('n = %d',n));
            legend(ax,[hl,hi],[labels(2:end),{'Ideal'}],'Location','best');
        end
    end
end

function drawWorkload(fig, results)
% Check how closely each sequence maintains a constant workload proxy.
    done = results(isfinite(results.N),:);
    if isempty(done)
        return
    end
    ns = unique(done.n)';
    cols = {'relativeUnknownsPerWorker','relativeLocalUnknownsPerWorker'};
    labels = {'Global unknowns per worker / baseline','Overlapping unknowns per worker / baseline'};
    tl = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
    for j = 1:2
        ax = nexttile(tl);
        hold(ax,'on');
        hl = gobjects(1,numel(ns));
        for i = 1:numel(ns)
            rows = sortedRows(done,done.n == ns(i),'workers');
            hl(i) = plot(ax,rows.workers,rows.(cols{j}),'-o','LineWidth',1.2);
        end
        hi = yline(ax,1,'k--');
        set(ax,'XScale','log');
        xticks(ax,unique(done.workers));
        xlim(ax,[min(done.workers)/1.2,max(done.workers)*1.2]);
        grid(ax,'on'); box(ax,'on');
        xlabel(ax,'p (workers)'); ylabel(ax,labels{j});
        title(ax,'Workload proxy (constant = 1)');
        entries = arrayfun(@(n) sprintf('n = %d',n),ns,'UniformOutput',false);
        legend(ax,[hl,hi],[entries,{'Constant'}],'Location','best');
    end
end

function names = scalabilityColumns()
% This driver's columns of the results CSV, after the shared ones of
% csvColumns:
%   k, nRows, nCols   the number of subdomains, in nRows rows and nCols
%                     columns
%   xSub, ySub        the size of each subdomain; the domain is
%                     (nCols*xSub) x (nRows*ySub)
%   c, omega          the Dirichlet value and the relaxation parameter
%                     additive Schwarz used (the case's omega_opt, or
%                     omegaFixed)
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

function names = omegaOptColumns()
% Appended last, with the names of Lap2DScalingWorkersFixedProblem's: each
% case's lambdaMin and lambdaMax, the extreme eigenvalues of P = B*A (from
% eigs), omegaOpt = 2/(lambdaMin + lambdaMax), and time_eigs, how long eigs
% took (on all threads; not part of any solver's time). The column omega
% holds the omega additive Schwarz used.
    names = {'lambdaMin', 'lambdaMax', 'omegaOpt', 'time_eigs'};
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
% first five as in Lap2DTDriver's summary).
    tags    = {'direct', 'pcg', 'Substructuring', 'multSchwarz', 'addSchwarz', 'ASpcg'};
    labels  = {'A\b', 'pcg (ichol)', 'Substructuring', 'Multiplicative Schwarz', ...
               'Additive Schwarz', 'AS-pcg'};
    colors  = lines(6);
    markers = {'v', 'o', 's', '^', 'd', 'p'};
end

function [out, tBest] = timeRuns(fun, nOut, nRepeats)
% Return the outputs of the fastest repetition, not the last repetition.
    out = cell(1, nOut);
    tBest = inf;
    for r = 1:nRepeats
        candidate = cell(1,nOut);
        tStart = tic;
        [candidate{1:nOut}] = fun();
        elapsed = toc(tStart);
        if elapsed < tBest
            tBest = elapsed;
            out = candidate;
        end
        clear candidate
    end
end

function [x, flag, relres, iter] = icholPcg(A, b, tol, maxit)
% pcg with an incomplete Cholesky preconditioner, built here so that its
% cost is part of pcg's run time, from a zero initial guess.
    L = ichol(A, struct('type', 'ict', 'droptol', 1e-2));
    [x, flag, relres, iter] = pcg(A, b, tol, maxit, L, L', zeros(size(b)));
end

function [x, flag, relres, iter] = asPcg(A, b, Jk, tol, maxit)
% pcg preconditioned by one-level additive Schwarz on the overlapping
% subdomains Jk, from a zero initial guess. The preconditioner applies
%   z = sum_j R_j' inv(A_j) R_j r,   A_j = A(Jk{j}, Jk{j}),
% with each A_j Cholesky-factored once, in parallel, as in addSchwarz, and
% the subdomain solves of each application done in parallel (applyAS).
% Its setup is part of the run time. pcg chooses its own step lengths, so
% there is no relaxation parameter.
    K = numel(Jk);
    L = cell(1, K);
    perm = cell(1, K);
    parfor j = 1:K
        [L{j}, ~, perm{j}] = chol(A(Jk{j}, Jk{j}), 'lower', 'vector');
    end
    [x, flag, relres, iter] = pcg(A, b, tol, maxit, @(r) applyAS(r, Jk, L, perm), [], ...
                                  zeros(size(b)));
end

function z = applyAS(r, Jk, L, perm)
% One application of asPcg's preconditioner: the subdomain solves in
% parallel, with the same forward and back substitutions as addSchwarz's
% sweeps, then their sum.
    K = numel(Jk);
    d = cell(1, K);
    parfor j = 1:K
        p = perm{j};
        rLocal = r(Jk{j});
        y = L{j} \ rLocal(p);           % forward substitution
        x = L{j}' \ y;                  % back substitution
        delta = zeros(numel(rLocal), 1);
        delta(p) = x;                   % back to the original ordering
        d{j} = delta;
    end
    z = zeros(size(r));
    for j = 1:K
        z(Jk{j}) = z(Jk{j}) + d{j};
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
    [~, ~] = asPcg(A, b, Jk, tol, maxIter);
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

function drawLayouts(fig, layouts, layoutNames, xSub, ySub, overlapUnits, width)
% Every layout in its own panel (see drawLayout).
    nT = size(layouts, 1);
    tl = tiledlayout(fig, ceil(nT/3), min(nT, 3), 'TileSpacing', 'compact', 'Padding', 'compact');
    for L = 1:nT
        geom = layoutGeometry(layouts(L, 1), layouts(L, 2), xSub, ySub, overlapUnits, width);
        ax = nexttile(tl);
        drawLayout(ax, geom, sprintf('%s: k = %d, %g x %g', layoutNames{L}, ...
                                     prod(layouts(L, :)), geom.W, geom.H));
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

function drawSubdomainSummary(fig, results, memBudgetGB)
% Redraws the summary against the worker count p (k = 4*p) from the cases
% done so far, one row of panels per n: the iterations of the iterative
% methods (substructuring's PCG included) and the runtime and peak memory
% of the five compared solvers. A\b is only a reference solution, not a
% performance comparator.
    clf(fig);
    done = results(~isnan(results.N), :);
    if height(done) == 0
        return
    end
    nValues = unique(done.n)';
    [tags, labels, colors, markers] = methodStyle();
    iterative = [2, 3, 4, 5, 6];        % pcg, substructuring, the two Schwarz methods, AS-pcg
    if ~any(done.iters_Substructuring > 0)
        iterative(iterative == 3) = [];  % S formed and solved directly: no iterations
    end
    compared = 2:numel(tags);
    tl = tiledlayout(fig, numel(nValues), 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for n = nValues
        rows = sortedRows(done, done.n == n, 'workers');

        % Iterations
        ax = nexttile(tl);
        hl = methodLines(ax, rows.workers, rows, 'iters_', tags, iterative, colors, markers);
        workerAxes(ax, done.workers, 'Iterations', sprintf('n = %d: iterations', n));
        statusLegend(ax, hl, labels(iterative), 'northwest');

        % Run time
        ax = nexttile(tl);
        hl = methodLines(ax, rows.workers, rows, 'time_', tags, compared, colors, markers);
        workerAxes(ax, done.workers, 'Time (s)', sprintf('n = %d: run time (k = 4p)', n));
        statusLegend(ax, hl, labels(compared), 'northwest');

        % Peak memory of each method, with the memory budget as a dashed line
        ax = nexttile(tl);
        hl = methodLines(ax, rows.workers, rows, 'mem_', tags, compared, colors, markers);
        yline(ax, memBudgetGB, '--', sprintf('%g GB budget', memBudgetGB), ...
              'Color', [0.5 0.5 0.5], 'LabelHorizontalAlignment', 'left');
        workerAxes(ax, done.workers, 'Peak memory (GB)', sprintf('n = %d: peak memory', n));
        mem = memBudgetGB;
        for q = compared
            mem = [mem; rows.(['mem_' tags{q}])]; %#ok<AGROW>
        end
        mem = mem(isfinite(mem) & mem > 0);
        ylim(ax, [min(mem)/1.5, max(mem)*1.5]);     % keeps the budget line in view
        statusLegend(ax, hl, labels(compared), 'northwest');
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
        rows = sortedRows(done, done.n == n, 'workers');
        for absolute = [false true]
            ax = nexttile(tl);
            [hl, yLab] = residualPanel(ax, rows.workers, rows, tags, compared, ...
                                       colors, markers, tol, absolute);
            workerAxes(ax, done.workers, yLab, sprintf('n = %d: %s', n, yLab));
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

function workerAxes(ax, p, yLab, ttl)
% Log scales and ticks at the tested worker counts.
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xticks(ax, unique(p));
    xlim(ax, [min(p)/1.25, max(p)*1.25]);
    grid(ax, 'on');
    box(ax, 'on');
    xlabel(ax, 'p (workers), k = 4p');
    ylabel(ax, yLab);
    title(ax, ttl, 'Interpreter', 'none');
end

%% Local functions shared by Lab2DTDriver and Lab2DGeometryDriver
% Common utilities from the other drivers. assessSolution additionally
% returns the absolute residual for this driver's residual plots.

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