function results = runICHOLComparison(cfg,cases)
% Shared IC-PCG benchmark engine. No other solvers, eigs or parpool calls.
% AI acknowledgement: created in part with ChatGPT.
% cases = [n,K,computationalThreads]. The builders and source match the
% original drivers. All timed solves use Cartesian numbering and ICT.
assert(exist('GaussSource','file')==2,'Missing GaussSource.m');
isT = strcmp(cfg.geometry,'T-shape');
if isT
    assert(exist('Lap2DTshape','file')==2,'Missing Lap2DTshape.m');
else
    assert(exist('Lap2D_kRectangles','file')==2,'Missing Lap2D_kRectangles.m');
end
assert(cfg.nRepeats>=1 && cfg.nRepeats==floor(cfg.nRepeats));
oldThreads = maxNumCompThreads;
restoreThreads = onCleanup(@() maxNumCompThreads(oldThreads)); %#ok<NASGU>
maxNumCompThreads('automatic');
allThreads = maxNumCompThreads;
requestedCases = cases;
skipped = unique(cases(cases(:,3)>allThreads,3));
cases = sortrows(unique(cases(cases(:,3)<=allThreads,:),'rows'),[1 2 3]);
assert(~isempty(cases),'No requested thread counts are supported on this machine.');
assert(all(cases(:)>0 & cases(:)==floor(cases(:))),'Invalid test cases.');
assert(all(mod(cases(:,1),4)==0),'Mesh sizes must be divisible by four to match m=n/4.');
outDir = fullfile(pwd,'DD results',[cfg.runName '_' ...
    char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(outDir),'Output directory already exists.');
mkdir(outDir);
diary(fullfile(outDir,[cfg.runName '_log.txt']));
closeDiary = onCleanup(@() diary('off')); %#ok<NASGU>
save(fullfile(outDir,'settings.mat'),'cfg','cases','requestedCases','allThreads');
writetable(array2table(cases,'VariableNames',{'n','k','workers'}),fullfile(outDir,'schedule.csv'));
fprintf('Results: %s\n',outDir);
fprintf('Cartesian ICT, droptol %.1e, tol %.1e, maxIter %d, repetitions %d\n', ...
    cfg.drop,cfg.cgTol,cfg.maxIter,cfg.nRepeats);
fprintf('Cases: %d | planned attempts: %d | available computational threads: %d\n', ...
    size(cases,1),size(cases,1)*cfg.nRepeats,allThreads);
if ~isempty(skipped), fprintf('Unsupported thread counts skipped: %s\n',mat2str(skipped')); end
fprintf('No thread pool: workers column denotes computational thread limit.\n');
results = table(); attempts = table();
% Warm-up matrices are small and separate from timed cases.
[Aw,bw] = buildCartesian(cfg,4,2*isT+4*(~isT));
warmed = [];
active = [NaN NaN];
for j = 1:size(cases,1)
    n = cases(j,1); k = cases(j,2); workers = cases(j,3);
    if any(active ~= [n k])
        clear A b
        maxNumCompThreads(allThreads);
        [A,b,NC,time_build,reorder_s] = buildCartesian(cfg,n,k);
        active = [n k];
    end
    N = size(A,1); h = 1/n; c = cfg.c; cgTol = cfg.cgTol;
    drop = cfg.drop; ordering = "Cartesian"; domain = string(cfg.geometry);
    maxNumCompThreads(workers);
    assert(maxNumCompThreads==workers,'Requested thread limit was not applied.');
    if ~ismember(workers,warmed)
        oneAttempt(Aw,bw,cfg); % untimed warm-up at this thread count
        warmed(end+1) = workers; %#ok<AGROW>
    end
    fprintf('\nCase %d/%d | %s | n=%d K=%d N=%d threads=%d | assembly %.3fs | reorder %.3fs\n', ...
        j,size(cases,1),cfg.geometry,n,k,N,workers,time_build,reorder_s);
    first = height(attempts)+1;
    for rep = 1:cfg.nRepeats
        a = oneAttempt(A,b,cfg);
        row = table(domain,n,k,N,NC,h,c,workers,drop,ordering,cgTol,rep,time_build,reorder_s, ...
            a.setup,a.solve,a.total,a.total+reorder_s,a.iter,a.flag,a.relres,a.trueRes, ...
            a.status,a.nnzL,a.factorMiB,a.message, ...
            'VariableNames',{'domain','n','k','N','NC','h','c','workers','droptol','ordering','cgTol', ...
            'repeat','time_build','reorder_s','setup_pcg','solve_pcg','time_pcg','time_pcg_with_reorder', ...
            'iters_pcg','flag_pcg','reported_relres_pcg','relres_pcg','status_pcg','nnz_L','L_MiB','message'});
        attempts = appendRows(attempts,row);
        writetable(attempts,fullfile(outDir,'attempts.csv'));
        fprintf('  rep %d/%d | setup %.3f solve %.3f total %.3f | iter %g | res %.3e | flag %g status %d\n', ...
            rep,cfg.nRepeats,a.setup,a.solve,a.total,a.iter,a.trueRes,a.flag,a.status);
        if a.status~=1 && strlength(a.message)>0, fprintf('  %s\n',char(a.message)); end
    end
    block = attempts(first:end,:);
    ok = block.status_pcg==1 & isfinite(block.time_pcg);
    available = find(ok);
    if isempty(available), available = find(isfinite(block.time_pcg)); end
    if isempty(available), available = 1; end
    [~,idx] = min(block.time_pcg(available));
    best = block(available(idx),:); % metrics all come from the selected run
    best.n_success = sum(ok);
    best.n_repeats = height(block);
    best.median_time_pcg = NaN;
    if any(ok), best.median_time_pcg = median(block.time_pcg(ok)); end
    best.poolWorkers = 0;
    best.m_built = 0;
    best.reused_overlap_baseline = isT;
    if isT
        % IC-PCG is independent of overlap; output matching join keys for
        % both original mesh studies without repeating the same solve.
        best.x1=cfg.x1; best.y1=cfg.y1; best.x2=cfg.x2; best.y2=cfg.y2; best.a=cfg.a;
        best.nRows=NaN; best.nCols=NaN; best.xSub=NaN; best.ySub=NaN;
        best.m=n/4; best.study=1;
        results=appendRows(results,best);
        best.m=2; best.study=2;
    else
        q=sqrt(k);
        best.x1=NaN; best.y1=NaN; best.x2=NaN; best.y2=NaN; best.a=NaN;
        best.nRows=q; best.nCols=q; best.xSub=cfg.W/q; best.ySub=cfg.H/q;
        best.m=n/4; best.study=5;
    end
    results = appendRows(results,best);
    writetable(results,fullfile(outDir,[cfg.runName '.csv']));
end
clear A b Aw bw
if cfg.makePlots
    try
        makePlots(results,cfg,outDir);
    catch ME
        warning('Plot export failed; CSV results are saved: %s',ME.message);
    end
end
fprintf('\nCompleted. Results saved in %s\n',outDir);
end

function [A,b,NC,time_build,reorder_s] = buildCartesian(cfg,n,k)
% p maps Cartesian indices to the builder's original arrowhead indices.
t=tic;
if strcmp(cfg.geometry,'T-shape')
    assert(k==2,'The standard T-shape has exactly two subdomains.');
    f=GaussSource(cfg.x1/2,cfg.y1,cfg.peak,cfg.width);
    [A,b,I1,I2,Gamma]=Lap2DTshape(cfg.x1,cfg.y1,cfg.x2,cfg.y2,cfg.a,n,f,cfg.c,0);
    p=[I1(:);Gamma(:);I2(:)]; NC=numel(Gamma);
    expected=(cfg.x1*n-1)*(cfg.y1*n-1)+(cfg.x2*n-1)*(cfg.y2*n-1)+(cfg.x2*n-1);
else
    q=sqrt(k);
    assert(q==floor(q) && mod(cfg.W,q)==0 && mod(cfg.H,q)==0,'Invalid rectangular partition.');
    f=GaussSource(cfg.W/2,cfg.H/2,cfg.peak,cfg.width);
    [A,b,~,Gamma,~,gridInds]=Lap2D_kRectangles(cfg.W/q,cfg.H/q,k,n,f,cfg.c,0,q);
    p=gridInds(:); NC=numel(Gamma);
    expected=(cfg.W*n-1)*(cfg.H*n-1);
end
time_build=toc(t);
N=size(A,1);
assert(N==expected && numel(b)==N && numel(p)==N,'Unexpected system size.');
assert(isequal(sort(p),(1:N)'), 'Invalid Cartesian permutation.');
clear I1 I2 Gamma gridInds
% Reorder on the assembly thread count; record cost separately.
t=tic;
A=A(p,p); b=b(p);
reorder_s=toc(t);
end

function a = oneAttempt(A,b,cfg)
a=struct('setup',NaN,'solve',NaN,'total',NaN,'iter',NaN,'flag',NaN, ...
    'relres',NaN,'trueRes',NaN,'status',-1,'nnzL',NaN,'factorMiB',NaN,'message',"");
try
    t=tic;
    L=ichol(A,struct('type','ict','droptol',cfg.drop));
    U=L'; % same preparation as ICOrderingStudyCombined.m
    a.setup=toc(t);
    a.nnzL=nnz(L); s=whos('L'); a.factorMiB=s.bytes/2^20;
    t=tic;
    [x,a.flag,a.relres,a.iter]=pcg(A,b,cfg.cgTol,cfg.maxIter,L,U,zeros(size(b)));
    a.solve=toc(t); a.total=a.setup+a.solve;
    clear L U
    a.trueRes=norm(b-A*x)/norm(b); % independent residual in Cartesian order
    a.status=double(a.flag==0 && a.trueRes<=cfg.cgTol);
    if a.status==0
        a.message="PCG flag " + string(a.flag) + ", true residual " + string(a.trueRes);
    end
catch ME
    a.message=string(ME.message);
end
end

function T = appendRows(T,row)
if isempty(T), T=row; else, T=[T;row]; end
end

function makePlots(T,cfg,outDir)
% IC-PCG curves only, ready for replacing the old baseline in the slides.
if strcmp(cfg.geometry,'T-shape')
    d=sortrows(T(T.study==1,:),'N');
    plotOne(d,'N','time_pcg','Number of unknowns N','Solver time (s)', ...
        'IC-PCG: Runtime vs. problem size','runtime_vs_problem_size',outDir,true,true);
    plotOne(d,'N','iters_pcg','Number of unknowns N','CG iterations', ...
        'IC-PCG: Iterations vs. problem size','iterations_vs_problem_size',outDir,true,true);
else
    d=sortrows(T(T.n==cfg.nPlot & T.workers==cfg.baseWorkers & T.k>1,:),'k');
    plotOne(d,'k','iters_pcg','Number of subdomains K','CG iterations', ...
        'IC-PCG: Iterations vs. subdomain count','iterations_vs_subdomain_count',outDir,false,true);
    d=sortrows(T(T.n==cfg.nPlot & T.k==cfg.plotK,:),'workers');
    plotOne(d,'workers','time_pcg','Computational threads p','Solver time (s)', ...
        'IC-PCG: Parallel scalability','parallel_scalability',outDir,true,true);
end
end

function plotOne(d,xcol,ycol,xlabelText,ylabelText,titleText,name,outDir,logx,logy)
if isempty(d), return; end
fig=figure('Visible','off','Color','w','Position',[100 100 900 550]);
closeFig=onCleanup(@() close(fig)); %#ok<NASGU>
ax=axes(fig); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
x=d.(xcol); y=d.(ycol); good=d.status_pcg==1 & isfinite(y);
yGood=y; yGood(~good)=NaN;
plot(ax,x,yGood,'--x','Color',[.25 .25 .25],'LineWidth',1.5,'MarkerSize',7,'DisplayName','IC-PCG');
bad=~good & isfinite(y);
if any(bad)
    plot(ax,x(bad),y(bad),'o','Color',[.25 .25 .25],'MarkerFaceColor','none', ...
        'LineStyle','none','MarkerSize',8,'DisplayName','Not converged');
end
if logx, set(ax,'XScale','log'); end
if ~strcmp(xcol,'N'), xticks(ax,unique(x)); end
if logy, set(ax,'YScale','log'); end
xlabel(ax,xlabelText); ylabel(ax,ylabelText); title(ax,titleText);
legend(ax,'Location','best'); set(ax,'FontSize',12);
exportgraphics(fig,fullfile(outDir,[name '.pdf']),'ContentType','vector');
exportgraphics(fig,fullfile(outDir,[name '.png']),'Resolution',200);
savefig(fig,fullfile(outDir,[name '.fig']));
end
