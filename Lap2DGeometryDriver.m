%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%% AI-GENERATED DRIVER %%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Lab2DGeometryDriver.m
% Compare ICCG, explicit substructuring, MS and AS on composite domains.
% A\b is used only as the error reference, once per case.
% Checkpoint CSV, console table and plots after each method/case pair.
% Keep only the current system, direct reference and current method solution.
% Compatible with the latest 925-line visualizeMySolution supplied
% on 2026-11-28: 23 inputs, 3 outputs, explicit axes, invisible figures.
% The visualizer itself is not modified by this driver.

clear; clc;

%% Settings
% Each row is {name, x1, y1, x2, y2, a}.
geoms = {
    'Square',        4, 2, 4, 2, 0
    'L-shape',       4, 2, 2, 2, 0
    'T-shape',       4, 2, 2, 2, 1
    'Asymmetric T',  5, 2, 2, 2, 1
    'Narrow T',      5, 2, 1, 2, 2
};

nList = [16 32 64 128 256 512 1028 2048 4096];
overlap = 0.25;
peak = 1;
width = 1;
sourceOnInterface = false;
c = 1;

cgTol = 1e-10;
cgMaxit = 10000;
omega = 0.7;
nRepeats = 1;
useParallel = true;
quickTest = false;

saveCSV = true;
csvFile = 'geometry_results.csv';
makePlots = true;
visualize = true;
closePlots = true;
plotDir = 'geometry_plots';
plotFormats = {'png','fig'};
resultsRoot = '';
logFile = 'geometry_log.txt';

opts.type = 'ict';
opts.droptol = 1e-3;
validateattributes(nRepeats,{'numeric'},{'scalar','integer','positive'});
if quickTest
    nList = nList(1);
end

%% Output directory and logging
if isempty(resultsRoot)
    try
        resultsRoot = fullfile(matlabdrive,'DD results');
    catch
        warning('MATLAB Drive unavailable. Saving under %s.',pwd);
        resultsRoot = pwd;
    end
end
[~,runName] = fileparts(csvFile);
runDir = fullfile(resultsRoot,[runName '_' ...
    char(datetime('now','Format','yyyy-MM-dd_HHmmssSSS'))]);
if ~isfolder(runDir), mkdir(runDir); end
csvFile = fullfile(runDir,csvFile);
plotDir = fullfile(runDir,plotDir);
logFile = fullfile(runDir,logFile);
if (makePlots || visualize) && ~isfolder(plotDir)
    mkdir(plotDir);
end

diary off
diary(logFile);
tAll = tic;
fprintf('Results for this run go to %s\n',runDir);

%% Parallel pool and compatibility checks
nWorkers = 0;
if useParallel && ~isempty(ver('parallel'))
    pool = gcp('nocreate');
    if isempty(pool), pool = parpool; end
    nWorkers = pool.NumWorkers;
end
fprintf('Parallel pool workers: %d\n',nWorkers);
assert(nargout('multSchwarz') >= 2 || nargout('multSchwarz') < 0, ...
    'multSchwarz must return [u,iter].');
assert(nargout('addSchwarz') >= 2 || nargout('addSchwarz') < 0, ...
    'addSchwarz must return [u,iter].');

%% Initialize the study
[gIdx,nIdx] = ndgrid(1:size(geoms,1),1:numel(nList));
nCol = nList(nIdx);
cases = [gIdx(:),nCol(:)];
nCases = size(cases,1);
methodTags = {'pcg','Substructuring','multSchwarz','addSchwarz'};
methodLabels = {'ICCG','Substructuring','Multiplicative Schwarz','Additive Schwarz'};
shortLabels = {'ICCG','Sub','MS','AS'};

% Status: 1 converged, 0 not converged, -1 failed, NaN not attempted.
% Substructuring has no iteration count. Preserve the previous CSV schema.
colNames = {'x1','y1','x2','y2','a','n','m','h','N','NC', ...
            'reference_available','flag_pcg'};
metricNames = {'time','err','relres','its','status'};
for j = 1:numel(methodTags)
    for q = 1:numel(metricNames)
        colNames{end+1} = [metricNames{q} '_' methodTags{j}]; %#ok<SAGROW>
    end
end
res = nan(nCases,numel(colNames));
results = checkpoint(csvFile,saveCSV,geoms,cases,res,colNames,0);

fprintf('\nerr = ||u - A\\b||_2 / ||A\\b||_2\n');
fprintf('relres = ||b - A*u||_2 / ||b||_2 (absolute if b = 0)\n');
fprintf('Times in seconds, fastest of %d runs.\n',nRepeats);
fprintf('Status: 1 converged, 0 not converged, -1 failed, NaN not attempted.\n');

%% Warm-up (outside timing)
[A0,b0,I10,I20,Gamma0,J10,J20] = Lap2DTshape(4,2,2,2,1,2, ...
    GaussSource(2,2,peak,width),c,1);
for j = 1:numel(methodTags)
    try
        solveMethod(methodTags{j},A0,b0,{I10,I20},Gamma0,{J10,J20}, ...
            cgTol,cgMaxit,omega,opts);
    catch err
        fprintf('Warm-up for %s failed: %s\n',methodLabels{j},err.message);
    end
end
clear A0 b0 I10 I20 Gamma0 J10 J20

%% Numerical experiments
for t = 1:nCases
    [name,x1,y1,x2,y2,a] = geoms{cases(t,1),:};
    n = cases(t,2);
    m = overlap*n;
    h = 1/n;
    res(t,1:8) = [x1,y1,x2,y2,a,n,m,h];
    fprintf('\n\n%s\nCase %d of %d: %s, n = %d, m = %g\n%s\n', ...
        repmat('=',1,80),t,nCases,name,n,m,repmat('=',1,80));
    results = checkpoint(csvFile,saveCSV,geoms,cases,res,colNames,t);

    % Construct the system only once for this case.
    try
        gridVals = [n*[x1,y1,x2,y2,a],m];
        assert(all(abs(gridVals-round(gridVals)) <= 1e-9), ...
            'Discretization parameters must be integers in grid units.');
        sourceFcn = makeSource(x1,y1,x2,a,peak,width,sourceOnInterface);
        [A,b,I1,I2,Gamma,J1,J2] = Lap2DTshape(x1,y1,x2,y2,a,n,sourceFcn,c,m);
    catch err
        fprintf('Assembly failed: %s\n',err.message);
        clear A b I1 I2 Gamma J1 J2
        printResults(results,t,nCases,shortLabels,'Assembly failed');
        continue
    end
    N = size(A,1);
    NC = numel(Gamma);
    res(t,9:10) = [N,NC];
    results = checkpoint(csvFile,saveCSV,geoms,cases,res,colNames,t);

    % Direct reference only. Never time it or use an iterative substitute.
    uRef = [];
    nRef = NaN;
    res(t,11) = 0;
    try
        uRef = A\b;
        assert(isreal(uRef) && numel(uRef) == N && all(isfinite(uRef(:))), ...
            'Direct reference is invalid or nonfinite.');
        uRef = uRef(:);
        nRef = norm(uRef,2);
        res(t,11) = 1;
    catch err
        uRef = [];
        nRef = NaN;
        fprintf('Direct reference unavailable: %s. Errors will be NaN.\n',err.message);
    end
    results = checkpoint(csvFile,saveCSV,geoms,cases,res,colNames,t);

    Ik = {I1,I2};
    Jk = {J1,J2};
    bNorm = norm(b,2);
    if bNorm == 0, bNorm = 1; end

    %% Process one method at a time
    for j = 1:numel(methodTags)
        cols = 12+(j-1)*5+(1:5);
        fprintf('\nRunning %s: %s, n = %d\n',methodLabels{j},name,n);
        u = [];
        validSolution = false;
        tAttempt = tic;
        try
            [out,tRun] = timeRuns(@() solveMethod(methodTags{j}, ...
                A,b,Ik,Gamma,Jk,cgTol,cgMaxit,omega,opts),3,nRepeats);
            u = out{1};
            iter = out{2};
            flag = out{3};
            clear out
            res(t,cols(1)) = tRun;
            res(t,cols(4)) = iter;
            if j == 1, res(t,12) = flag; end
            assert(isnumeric(u) && isvector(u) && numel(u) == N && ...
                isreal(u) && all(isfinite(u(:))), ...
                'Solver returned an invalid or nonfinite solution.');
            u = u(:);
            relres = norm(b-A*u,2)/bNorm;
            relerr = NaN;
            if ~isempty(uRef) && isfinite(nRef) && nRef > 0
                relerr = norm(u-uRef,2)/nRef;
            end
            res(t,cols(2:3)) = [relerr,relres];
            if isfinite(relres)
                validSolution = true;
                res(t,cols(5)) = double(relres <= cgTol && (j ~= 1 || flag == 0));
            else
                res(t,cols(5)) = -1;
            end
            if res(t,cols(5)) ~= 1
                fprintf('%s did not pass convergence checks (residual %.3e).\n', ...
                    methodLabels{j},relres);
            end
        catch err
            if isnan(res(t,cols(1)))
                res(t,cols(1)) = toc(tAttempt);
            end
            res(t,cols(5)) = -1;
            validSolution = false;
            fprintf('%s failed: %s\n',methodLabels{j},err.message);
        end
        clear out

        % Save numerical results BEFORE plotting, even after a failure.
        results = checkpoint(csvFile,saveCSV,geoms,cases,res,colNames,t);
        printResults(results,t,nCases,shortLabels,methodLabels{j});

        % Update the summary for this resolution, retaining prior n files.
        if makePlots
            try
                saveSummary(results,geoms,n,methodTags,methodLabels,plotDir,plotFormats);
            catch err
                fprintf('Summary plotting failed: %s\n',err.message);
            end
        end

        % Save this method's spatial figure before starting the next solver.
        if visualize && validSolution
            if isempty(uRef)
                fprintf('Spatial plots skipped: direct reference unavailable.\n');
            else
                plotSolution(u,A,b,I1,I2,Gamma,J1,J2,x1,y1,x2,y2,a, ...
                    n,m,c,sourceFcn,uRef,name,methodTags{j},methodLabels{j}, ...
                    plotDir,plotFormats,closePlots);
            end
        end

        % No solution vectors from completed methods are retained.
        clear u out iter flag relerr relres
        fprintf('%s checkpoint complete.\n',methodLabels{j});
    end

    % Release all data associated with this case before the next assembly.
    clear A b I1 I2 Gamma J1 J2 Ik Jk uRef sourceFcn
    fprintf('\nCase %d of %d completed.\n\n',t,nCases);
end

%% Final results
results = checkpoint(csvFile,saveCSV,geoms,cases,res,colNames,nCases);
printResults(results,nCases,nCases,shortLabels,'FINAL RESULTS');
fprintf('\nTotal time: %.2f h. Results: %s\n',toc(tAll)/3600,runDir);
diary off

%% Local functions
function results = checkpoint(csvFile,saveCSV,geoms,cases,res,colNames,t)
% Keep an up-to-date table in the workspace. Replace CSV only after writing
% its new contents to a temporary file in the same directory.
    rows = 1:t;
    results = [table(geoms(cases(rows,1),1),'VariableNames',{'domain'}), ...
               array2table(res(rows,:),'VariableNames',colNames)];
    if ~saveCSV, return; end
    folder = fileparts(csvFile);
    if ~isfolder(folder), mkdir(folder); end
    tmp = [tempname(folder) '.csv'];
    writetable(results,tmp);
    [ok,msg] = movefile(tmp,csvFile,'f');
    if ~ok
        error('CSV checkpoint failed: %s. Temporary copy: %s',msg,tmp);
    end
end

function printResults(results,t,nCases,labels,stage)
% Print the complete table so far, including partially completed rows.
    rule = repmat('=',1,248);
    fprintf('\n\n%s\nCase %d of %d: %s\n%s\n',rule,t,nCases,stage,rule);
    fprintf('%-13s %5s %5s %10s %6s |','domain','n','m','N','NC');
    for j = 1:numel(labels), fprintf(' %-46s |',labels{j}); end
    fprintf(' %6s\n','ICflag');
    fprintf('%-43s |','');
    for j = 1:numel(labels)
        fprintf(' %10s %10s %10s %6s %6s |','time','err','relres','its','status');
    end
    fprintf('\n%s\n',repmat('-',1,248));
    tags = {'pcg','Substructuring','multSchwarz','addSchwarz'};
    metrics = {'time','err','relres','its','status'};
    for r = 1:height(results)
        fprintf('%-13s %5g %5g %10g %6g |',results.domain{r}, ...
            results.n(r),results.m(r),results.N(r),results.NC(r));
        for j = 1:numel(tags)
            vals = nan(1,5);
            for q = 1:5
                v = results.([metrics{q} '_' tags{j}]);
                vals(q) = v(r);
            end
            fprintf(' %10.4g %10.2e %10.2e %6g %6g |',vals);
        end
        fprintf(' %6g\n',results.flag_pcg(r));
    end
    fprintf('%s\n\n',rule);
end

function saveSummary(results,geoms,n,tags,labels,folder,formats)
% One cumulative four-panel summary per n. Only the current n is redrawn.
% The summary is saved and closed even if an export throws an error.
    rows = results(results.n == n,:);
    if isempty(rows), return; end
    domainNames = geoms(:,1)';
    [~,pos] = ismember(rows.domain,domainNames);
    lineColors = lines(4);
    markers = {'o','s','^','d'};
    dodge = [-0.18,-0.06,0.06,0.18];
    metrics = {'time','err','relres','its'};
    yLabels = {'Time (s)','||u-u_{direct}||_2 / ||u_{direct}||_2', ...
               '||b-Au||_2 / ||b||_2','Iterations / sweeps'};
    titles = {'Runtime','Relative error','True relative residual','Iteration count'};
    fig = figure('Visible','off','Position',[50,50,1500,850], ...
        'Name',sprintf('Geometry summary, n = %d',n));
    cleanup = onCleanup(@() closeIfValid(fig)); %#ok<NASGU>
    for q = 1:4
        ax = subplot(2,2,q,'Parent',fig);
        hold(ax,'on');
        methods = 1:4;
        if q == 4, methods = [1,3,4]; end
        hh = gobjects(numel(methods),1);
        for k = 1:numel(methods)
            j = methods(k);
            vals = rows.([metrics{q} '_' tags{j}]);
            status = rows.(['status_' tags{j}]);
            vals(status == -1 | isnan(status) | ~isfinite(vals)) = NaN;
            if q ~= 4, vals(vals <= 0) = NaN; end
            % Filled markers: converged. Hollow markers: not converged.
            good = vals; good(status ~= 1) = NaN;
            bad = vals; bad(status ~= 0) = NaN;
            hh(k) = plot(ax,pos+dodge(j),good,markers{j}, ...
                'LineStyle','none','Color',lineColors(j,:), ...
                'MarkerFaceColor',lineColors(j,:),'MarkerSize',7);
            plot(ax,pos+dodge(j),bad,markers{j}, ...
                'LineStyle','none','Color',lineColors(j,:), ...
                'MarkerFaceColor','none','MarkerSize',7,'HandleVisibility','off');
        end
        if q ~= 4, set(ax,'YScale','log'); end
        ylabel(ax,yLabels{q});
        title(ax,titles{q});
        legend(ax,hh,labels(methods),'Location','best');
        xticks(ax,1:numel(domainNames));
        xticklabels(ax,domainNames);
        xlim(ax,[0.5,numel(domainNames)+0.5]);
        grid(ax,'on'); box(ax,'on');
    end
    sgtitle(fig,sprintf('Geometry study, n = %d (h = %.3g)',n,1/n));
    saveFigure(fig,folder,sprintf('summary_n%04d',n),formats);
end

function plotSolution(u,A,b,I1,I2,Gamma,J1,J2,x1,y1,x2,y2,a, ...
    n,m,c,sourceFcn,uRef,name,tag,label,folder,formats,closePlots)
% Use the latest visualization interface without modifying its source.
% The final input supplies uDirect; the five preceding empty inputs use
% the visualizer defaults. Its figures are already created invisibly.
% Capture diagnostic output to exclude direct-reference statistics from
% the console/log, as requested. The driver still records solver metrics.
    oldFigures = findall(groot,'Type','figure');
    fig = [];
    try
        reference = struct('uDirect',uRef);
        plotLog = evalc(['[fig,stats] = visualizeMySolution(' ...
            'u,A,b,I1,I2,Gamma,J1,J2,x1,y1,x2,y2,a,n,m,c,sourceFcn,' ...
            '[],[],[],[],[],reference);']); %#ok<NASGU>
        clear plotLog
        set(fig,'Visible','off','Name',sprintf('%s, %s, n = %d',label,name,n));
        sgtitle(fig,sprintf('%s: %s, n = %d, m = %g (N = %d)', ...
            label,name,n,m,stats.numUnknowns),'FontSize',16,'FontWeight','bold');
        domainTag = regexprep(lower(name),'[^a-z0-9]+','_');
        saveFigure(fig,folder,sprintf('%s_n%04d_%s',domainTag,n,tag),formats);
        if closePlots, closeIfValid(fig); end
    catch err
        fprintf('%s spatial plotting failed: %s\n',label,err.message);
        % Also clean up a figure created before the visualizer threw an error.
        currentFigures = findall(groot,'Type','figure');
        for q = 1:numel(currentFigures)
            if ~any(currentFigures(q) == oldFigures)
                closeIfValid(currentFigures(q));
            end
        end
    end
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
    iter = NaN;
    flag = NaN;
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
    L = ichol(A,opts);
    [u,flag,~,iter] = pcg(A,b,tol,maxIter,L,L');
end

function sourceFcn = makeSource(x1,y1,x2,a,peak,width,onInterface)
    if onInterface
        sourceFcn = GaussSource(a+x2/2,y1,peak,width);
    else
        sourceFcn = GaussSource(x1/2,y1,peak,width);
    end
end

function saveFigure(fig,folder,name,formats)
% Save each format to a temporary file before replacing its checkpoint.
    set(fig,'Visible','off');
    drawnow;
    for i = 1:numel(formats)
        ext = formats{i};
        file = fullfile(folder,[name '.' ext]);
        tmp = [tempname(folder) '.' ext];
        if strcmpi(ext,'fig')
            savefig(fig,tmp);
        else
            exportgraphics(fig,tmp,'Resolution',150);
        end
        [ok,msg] = movefile(tmp,file,'f');
        if ~ok, error('Figure checkpoint failed: %s',msg); end
    end
end

function closeIfValid(fig)
    if ~isempty(fig) && isgraphics(fig,'figure')
        close(fig);
    end
end
