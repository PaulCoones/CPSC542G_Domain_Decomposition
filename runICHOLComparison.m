function results = runICHOLComparison(cfg,cases)
% IC-PCG-only benchmark with original mesh / partition CSV schemas.
% AI acknowledgement: created in part with ChatGPT.
% Primary CSVs have the exact original columns, in the original order.
% Extra IC-specific diagnostics are in attempts.csv and summary_details.csv.
% No Schwarz, substructuring or spectrum solves are performed.
isT = strcmp(cfg.geometry,'T-shape');
if ~isfield(cfg,'useParallel'), cfg.useParallel = true; end
if ~isfield(cfg,'computeReference'), cfg.computeReference = true; end
assert(exist('GaussSource','file')==2,'Missing GaussSource.m');
if isT
    assert(exist('Lap2DTshape','file')==2,'Missing Lap2DTshape.m');
else
    assert(exist('Lap2D_kRectangles','file')==2,'Missing Lap2D_kRectangles.m');
end
assert(cfg.nRepeats>=1 && cfg.nRepeats==floor(cfg.nRepeats));
oldThreads = maxNumCompThreads;
restoreThreads = onCleanup(@() maxNumCompThreads(oldThreads)); %#ok<NASGU>
maxNumCompThreads('automatic'); allThreads = maxNumCompThreads;
requestedCases = cases;
skipped = unique(cases(cases(:,3)>allThreads,3));
cases = sortrows(unique(cases(cases(:,3)<=allThreads,:),'rows'),[1 2 3]);
assert(~isempty(cases),'No requested thread counts are supported.');
assert(all(cases(:)>0 & cases(:)==floor(cases(:))),'Invalid test cases.');
assert(all(mod(cases(:,1),4)==0),'Mesh sizes must be divisible by four.');
usePool = cfg.useParallel && ~isempty(ver('parallel'));
outDir = fullfile(pwd,'DD results',[cfg.runName '_' ...
    char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(outDir),'Output directory already exists.'); mkdir(outDir);
diary(fullfile(outDir,[cfg.runName '_log.txt']));
closeDiary = onCleanup(@() diary('off')); %#ok<NASGU>
save(fullfile(outDir,'settings.mat'),'cfg','cases','requestedCases','allThreads');
writeAtomic(array2table(cases,'VariableNames',{'n','k','workers'}),fullfile(outDir,'schedule.csv'));
mainFile = fullfile(outDir,[cfg.runName '.csv']);
detailFile = fullfile(outDir,'summary_details.csv');
attemptFile = fullfile(outDir,'attempts.csv');
statsFile = fullfile(outDir,[cfg.runName '_solution_stats.txt']);
fprintf('Results: %s\n',outDir);
fprintf('Cartesian ICT, droptol %.1e, tol %.1e, maxIter %d, repetitions %d\n', ...
    cfg.drop,cfg.cgTol,cfg.maxIter,cfg.nRepeats);
fprintf('Cases: %d | planned attempts: %d | available computational threads: %d\n', ...
    size(cases,1),size(cases,1)*cfg.nRepeats,allThreads);
if ~isempty(skipped), fprintf('Unsupported thread counts skipped: %s\n',mat2str(skipped')); end
fprintf('Reference enabled: %d | thread pool requested: %d | supported: %d\n',cfg.computeReference,cfg.useParallel,usePool);
fprintf('m=0 assembly; mesh baseline reused for both overlap rows.\n');
fprintf('Peak memory = total resident MATLAB process memory in GiB, not factor storage.\n');
if ~resetPeakMemory()
    fprintf('Linux VmHWM reset unavailable: peak-memory columns will be NaN when tracking fails.\n');
end
results=emptySchema(isT); details=table(); attempts=table();
writeAtomic(results,mainFile);
[Aw,bw] = buildCartesian(cfg,4,2*isT+4*(~isT));
% Warm up both code paths before the first measured assembly.
if cfg.computeReference, xw=Aw\bw; clear xw; end
oneAttempt(Aw,bw,[],cfg);
active=[NaN NaN]; warmed=[]; uRef=[];
for j=1:size(cases,1)
    n=cases(j,1); k=cases(j,2); workers=cases(j,3);
    if any(active ~= [n k])
        clear A b uRef
        maxNumCompThreads(allThreads);
        [A,b,NC,time_build,reorder_s,mem_build,mem_reorder] = buildCartesian(cfg,n,k);
        active=[n k];
        uRef=[]; refTime=NaN; refRes=NaN; refAbs=NaN;
        % Partition driver originally computes an all-core reference once.
        % The timed direct solves below then use each worker count.
        if ~isT && cfg.computeReference
            [uRef,refTime,refRes,refAbs,~] = directRuns(A,b,1);
        end
    end
    N=size(A,1); h=1/n; c=cfg.c; cgTol=cfg.cgTol; bNorm=norm(b);
    drop=cfg.drop; ordering="Cartesian"; domain=domainLabel(cfg,k);
    poolWorkers=0;
    if usePool
        poolWorkers=useThreadPool(workers);
        if poolWorkers~=workers
            fprintf('Thread pool unavailable for p=%d; continuing with computational threads only.\n',workers);
        end
    end
    % Direct timings follow the original thread convention: all cores for
    % the mesh, selected workers for the rectangular partition study.
    directThreads=workers;
    if isT, directThreads=allThreads; end
    maxNumCompThreads(directThreads);
    time_direct=NaN; relres_direct=NaN; absres_direct=NaN; mem_direct=NaN;
    if cfg.computeReference
        [uDirect,time_direct,relres_direct,absres_direct,mem_direct]=directRuns(A,b,cfg.nRepeats);
        if isT || isempty(uRef)
            uRef=uDirect; refTime=time_direct; refRes=relres_direct; refAbs=absres_direct;
        end
        clear uDirect
    end
    maxNumCompThreads(workers);
    assert(maxNumCompThreads==workers,'Requested thread limit was not applied.');
    if ~ismember(workers,warmed)
        oneAttempt(Aw,bw,[],cfg);
        warmed(end+1)=workers; %#ok<AGROW>
    end
    fprintf('\nCase %d/%d | %s | n=%d K=%d N=%d threads=%d pool=%d | assembly %.3fs | reorder %.3fs\n', ...
        j,size(cases,1),char(domain),n,k,N,workers,poolWorkers,time_build,reorder_s);
    fprintf('  direct time %.3f s | relres %.3e | peak %.3f GiB\n',time_direct,relres_direct,mem_direct);
    first=height(attempts)+1;
    for rep=1:cfg.nRepeats
        a=oneAttempt(A,b,uRef,cfg);
        row=table(domain,n,k,N,NC,h,c,workers,poolWorkers,drop,ordering,cgTol,bNorm,rep, ...
            time_build,mem_build,reorder_s,mem_reorder,time_direct,mem_direct,relres_direct,absres_direct, ...
            refTime,refRes,refAbs,a.setup,a.solve,a.total,a.total+reorder_s,a.iter,a.flag, ...
            a.relres,a.trueRes,a.absRes,a.err,a.status,a.mem,a.nnzL,a.factorMiB,a.message, ...
            'VariableNames',{'domain','n','k','N','NC','h','c','workers','poolWorkers','droptol','ordering','cgTol','bNorm','repeat', ...
            'time_build','mem_build','reorder_s','mem_reorder','time_direct','mem_direct','relres_direct','absres_direct', ...
            'reference_time','reference_relres','reference_absres','setup_pcg','solve_pcg','time_pcg','time_pcg_with_reorder', ...
            'iters_pcg','flag_pcg','reported_relres_pcg','relres_pcg','absres_pcg','err_pcg','status_pcg','mem_pcg','nnz_L','L_MiB','message'});
        attempts=appendRows(attempts,row); writeAtomic(attempts,attemptFile);
        fprintf('  rep %d/%d | setup %.3f solve %.3f total %.3f | iter %g | err %.3e | res %.3e | peak %.3f GiB | flag %g status %d\n', ...
            rep,cfg.nRepeats,a.setup,a.solve,a.total,a.iter,a.err,a.trueRes,a.mem,a.flag,a.status);
        if strlength(a.message)>0, fprintf('  %s\n',char(a.message)); end
        % Checkpoint after EACH repetition, including the current case.
        block=attempts(first:end,:);
        best=selectBest(block);
        best.m_built=0;
        best.reused_overlap_baseline=isT;
        % Both overlap labels refer to ONE measured IC baseline; all build,
        % direct and memory fields are also reused, not separately measured.
        if isT
            best.x1=cfg.x1; best.y1=cfg.y1; best.x2=cfg.x2; best.y2=cfg.y2; best.a=cfg.a;
            best.nRows=NaN; best.nCols=NaN; best.xSub=NaN; best.ySub=NaN;
            best.m=n/4; best.study=1;
            current=best; best.m=2; best.study=2;
            current=appendRows(current,best);
        else
            q=sqrt(k);
            best.x1=NaN; best.y1=NaN; best.x2=NaN; best.y2=NaN; best.a=NaN;
            best.nRows=q; best.nCols=q; best.xSub=cfg.W/q; best.ySub=cfg.H/q;
            best.m=n/4; best.study=5; current=best;
        end
        provisional=appendRows(details,current);
        writeAtomic(provisional,detailFile);
        results=toOriginalSchema(provisional,isT);
        writeAtomic(results,mainFile);
    end
    details=provisional;
    appendStats(statsFile,current(1,:));
end
clear A b Aw bw uRef
if cfg.makePlots
    try, makePlots(results,cfg,outDir);
    catch ME, warning('Plot export failed; CSV results are saved: %s',ME.message); end
end
fprintf('\nCompleted. Results saved in %s\n',outDir);
end

function [A,b,NC,time_build,reorder_s,mem_build,mem_reorder] = buildCartesian(cfg,n,k)
% Same system and source as original; m=0 avoids unused overlap storage.
tracking=resetPeakMemory(); t=tic;
if strcmp(cfg.geometry,'T-shape')
    assert(k==2,'The T-shape has two subdomains.');
    f=GaussSource(cfg.x1/2,cfg.y1,cfg.peak,cfg.width);
    [A,b,I1,I2,Gamma]=Lap2DTshape(cfg.x1,cfg.y1,cfg.x2,cfg.y2,cfg.a,n,f,cfg.c,0);
    p=[I1(:);Gamma(:);I2(:)]; NC=numel(Gamma);
    expected=(cfg.x1*n-1)*(cfg.y1*n-1)+(cfg.x2*n-1)*(cfg.y2*n-1)+(cfg.x2*n-1);
else
    q=sqrt(k);
    assert(q==floor(q) && mod(cfg.W,q)==0 && mod(cfg.H,q)==0,'Invalid partition.');
    f=GaussSource(cfg.W/2,cfg.H/2,cfg.peak,cfg.width);
    [A,b,~,Gamma,~,gridInds]=Lap2D_kRectangles(cfg.W/q,cfg.H/q,k,n,f,cfg.c,0,q);
    p=gridInds(:); NC=numel(Gamma); expected=(cfg.W*n-1)*(cfg.H*n-1);
end
time_build=toc(t); mem_build=readPeak(tracking);
N=size(A,1);
assert(N==expected && numel(b)==N && numel(p)==N,'Unexpected system size.');
assert(isequal(sort(p),(1:N)'), 'Invalid Cartesian permutation.');
clear I1 I2 Gamma gridInds
tracking=resetPeakMemory(); t=tic;
A=A(p,p); b=b(p); reorder_s=toc(t); mem_reorder=readPeak(tracking);
end

function [u,tBest,rr,ar,mem] = directRuns(A,b,nRepeats)
% Fastest successful direct solve with its matching output. Reference is
% computed on the same Cartesian system; exact solution is permutation invariant.
u=[]; tBest=inf; rr=NaN; ar=NaN; tracking=resetPeakMemory();
for r=1:nRepeats
    try
        t=tic; x=A\b; elapsed=toc(t);
        if isreal(x) && all(isfinite(x(:))) && elapsed<tBest
            u=x; tBest=elapsed;
        end
        clear x
    catch ME
        fprintf('  Direct solve failed: %s\n',ME.message);
    end
end
if isempty(u), tBest=NaN; else
    ar=norm(b-A*u); bn=norm(b); if bn==0, bn=1; end
    rr=ar/bn;
end
mem=readPeak(tracking);
end

function a=oneAttempt(A,b,uRef,cfg)
a=struct('setup',NaN,'solve',NaN,'total',NaN,'iter',NaN,'flag',NaN, ...
    'relres',NaN,'trueRes',NaN,'absRes',NaN,'err',NaN,'status',-1, ...
    'mem',NaN,'nnzL',NaN,'factorMiB',NaN,'message',"");
tracking=resetPeakMemory();
try
    t=tic; L=ichol(A,struct('type','ict','droptol',cfg.drop)); U=L'; a.setup=toc(t);
    a.nnzL=nnz(L); s=whos('L'); a.factorMiB=s.bytes/2^20;
    t=tic;
    [x,a.flag,a.relres,a.iter]=pcg(A,b,cfg.cgTol,cfg.maxIter,L,U,zeros(size(b)));
    a.solve=toc(t); a.total=a.setup+a.solve;
    clear L U
    if isreal(x) && numel(x)==numel(b) && all(isfinite(x(:)))
        a.absRes=norm(b-A*x); bn=norm(b); if bn==0, bn=1; end
        a.trueRes=a.absRes/bn;
        if ~isempty(uRef) && norm(uRef)>0, a.err=norm(x-uRef)/norm(uRef); end
        a.status=double(a.flag==0 && a.trueRes<=cfg.cgTol);
        if a.status==0, a.message="PCG flag " + string(a.flag) + ", true residual " + string(a.trueRes); end
    else
        a.message="Invalid PCG solution";
    end
catch ME
    a.message=string(ME.message);
end
a.mem=readPeak(tracking);
end

function best=selectBest(block)
ok=block.status_pcg==1 & isfinite(block.time_pcg);
available=find(ok);
if isempty(available), available=find(isfinite(block.time_pcg)); end
if isempty(available), available=1; end
[~,idx]=min(block.time_pcg(available)); best=block(available(idx),:);
best.selected_mem_pcg=best.mem_pcg;
% Original mem_pcg describes the peak across all timed repetitions,
% rather than the peak of only the fastest one.
v=block.mem_pcg(isfinite(block.mem_pcg));
if isempty(v), best.mem_pcg=NaN; else, best.mem_pcg=max(v); end
best.n_success=sum(ok); best.n_repeats=height(block);
best.median_time_pcg=NaN;
if any(ok), best.median_time_pcg=median(block.time_pcg(ok)); end
best.periter_pcg=NaN;
if isfinite(best.iters_pcg) && best.iters_pcg>0
    best.periter_pcg=best.solve_pcg/best.iters_pcg;
end
end

function label=domainLabel(cfg,k)
if strcmp(cfg.geometry,'T-shape'), label="T-shape"; return; end
q=sqrt(k);
if q==1
    label=string(sprintf('1x1 (one %gx%g domain)',cfg.W,cfg.H));
else
    label=string(sprintf('%dx%d (%gx%g subdomains)',q,q,cfg.W/q,cfg.H/q));
end
end

function T=toOriginalSchema(D,isT)
% Start all unmeasured statistics at NaN. Never put IC data in other methods.
T=table(D.domain,'VariableNames',{'domain'});
names=schemaNames(isT);
for i=2:numel(names)
    f=names{i};
    if ismember(f,D.Properties.VariableNames), T.(f)=D.(f);
    else, T.(f)=nan(height(D),1); end
end
end

function T=emptySchema(isT)
names=schemaNames(isT);
T=table(strings(0,1),'VariableNames',{'domain'});
for i=2:numel(names), T.(names{i})=zeros(0,1); end
end

function names=schemaNames(isT)
% Exact header order of the uploaded final_mesh(1)(1).csv and
% find_optimal_num_subdomains(2).csv; keep future merges straightforward.
if isT
    names={'domain', 'x1', 'y1', 'x2', 'y2', 'a', 'n', ...
        'm', 'h', 'study', 'N', 'NC', 'time_build', 'mem_build', ...
        'time_direct', 'mem_direct', 'err_pcg', 'time_pcg', 'iters_pcg', 'mem_pcg', 'relres_pcg', ...
        'status_pcg', 'flag_pcg', 'err_Substructuring', 'time_Substructuring', 'mem_Substructuring', 'relres_Substructuring', 'status_Substructuring', ...
        'err_multSchwarz', 'time_multSchwarz', 'iters_multSchwarz', 'mem_multSchwarz', 'relres_multSchwarz', 'status_multSchwarz', 'err_addSchwarz', ...
        'time_addSchwarz', 'iters_addSchwarz', 'mem_addSchwarz', 'relres_addSchwarz', 'status_addSchwarz', 'k', 'nRows', ...
        'nCols', 'xSub', 'ySub', 'c', 'omega', 'workers', 'poolWorkers', ...
        'relres_direct', 'err_ASpcg', 'time_ASpcg', 'iters_ASpcg', 'mem_ASpcg', 'relres_ASpcg', 'status_ASpcg', ...
        'flag_ASpcg', 'cgTol', 'bNorm', 'absres_direct', 'absres_pcg', 'absres_Substructuring', 'absres_multSchwarz', ...
        'absres_addSchwarz', 'absres_ASpcg', 'iters_Substructuring', 'cg_Substructuring'};
else
    names={'domain', 'x1', 'y1', 'x2', 'y2', 'a', 'n', ...
        'm', 'h', 'study', 'N', 'NC', 'time_build', 'mem_build', ...
        'time_direct', 'mem_direct', 'err_pcg', 'time_pcg', 'iters_pcg', 'mem_pcg', 'relres_pcg', ...
        'status_pcg', 'flag_pcg', 'err_Substructuring', 'time_Substructuring', 'mem_Substructuring', 'relres_Substructuring', 'status_Substructuring', ...
        'err_multSchwarz', 'time_multSchwarz', 'iters_multSchwarz', 'mem_multSchwarz', 'relres_multSchwarz', 'status_multSchwarz', 'err_addSchwarz', ...
        'time_addSchwarz', 'iters_addSchwarz', 'mem_addSchwarz', 'relres_addSchwarz', 'status_addSchwarz', 'k', 'nRows', ...
        'nCols', 'xSub', 'ySub', 'c', 'omega', 'workers', 'poolWorkers', ...
        'relres_direct', 'err_ASpcg', 'time_ASpcg', 'iters_ASpcg', 'mem_ASpcg', 'relres_ASpcg', 'status_ASpcg', ...
        'flag_ASpcg', 'cgTol', 'bNorm', 'absres_direct', 'absres_pcg', 'absres_Substructuring', 'absres_multSchwarz', ...
        'absres_addSchwarz', 'absres_ASpcg', 'lambdaMin', 'lambdaMax', 'omegaOpt', 'time_eigs', 'setup_pcg', ...
        'setup_multSchwarz', 'setup_addSchwarz', 'setup_ASpcg', 'periter_pcg', 'periter_multSchwarz', 'periter_addSchwarz', 'periter_ASpcg', ...
        'iters_Substructuring', 'cg_Substructuring'};
end
end

function ok=resetPeakMemory()
% Same Linux VmHWM reset as the original benchmark drivers.
ok=false;
fid=fopen('/proc/self/clear_refs','w'); if fid<0, return; end
try
    n=fprintf(fid,'5'); rc=fclose(fid); ok=(n==1 && rc==0);
catch
    try, fclose(fid); catch, end
end
end

function gb=readPeak(tracking)
gb=NaN; if ~tracking, return; end
fid=fopen('/proc/self/status','r'); if fid<0, return; end
s=fread(fid,Inf,'*char')'; fclose(fid);
tok=regexp(s,'VmHWM:\s*(\d+)','tokens','once');
if ~isempty(tok), gb=str2double(tok{1})/2^20; end
end

function count=useThreadPool(p)
count=0;
try
    pool=gcp('nocreate');
    if ~isempty(pool) && ~(isa(pool,'parallel.ThreadPool') && pool.NumWorkers==p)
        delete(pool); pool=[];
    end
    if isempty(pool), pool=parpool('Threads',p); end
    count=pool.NumWorkers;
catch ME
    fprintf('Could not start thread pool: %s\n',ME.message);
end
end

function writeAtomic(T,path)
tmp=[tempname(fileparts(path)) '.csv'];
writetable(T,tmp);
[ok,msg]=movefile(tmp,path,'f');
if ~ok, error('Could not save %s: %s',path,msg); end
end

function appendStats(path,row)
fid=fopen(path,'a'); if fid<0, warning('Could not write %s',path); return; end
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'\n%s | n=%d | K=%d | workers=%d | Cartesian ICT droptol=%.1e\n', ...
    char(row.domain),row.n,row.k,row.workers,row.droptol);
fprintf(fid,'N=%d NC=%d ||b||=%.8e | direct time=%.6g relres=%.8e absres=%.8e peak=%.6g GiB\n', ...
    row.N,row.NC,row.bNorm,row.time_direct,row.relres_direct,row.absres_direct,row.mem_direct);
fprintf(fid,'IC-PCG time=%.6g setup=%.6g solve=%.6g iterations=%g flag=%g status=%g\n', ...
    row.time_pcg,row.setup_pcg,row.solve_pcg,row.iters_pcg,row.flag_pcg,row.status_pcg);
fprintf(fid,'error=%.8e relres=%.8e absres=%.8e peak=%.6g GiB nnz(L)=%g factor=%.6g MiB\n', ...
    row.err_pcg,row.relres_pcg,row.absres_pcg,row.mem_pcg,row.nnz_L,row.L_MiB);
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
    plotOne(d,'N','mem_pcg','Number of unknowns N','Peak MATLAB memory (GiB)', ...
        'IC-PCG: Peak memory vs. problem size','memory_vs_problem_size',outDir,true,true);
else
    d=sortrows(T(T.n==cfg.nPlot & T.workers==cfg.baseWorkers & T.k>1,:),'k');
    plotOne(d,'k','iters_pcg','Number of subdomains K','CG iterations', ...
        'IC-PCG: Iterations vs. subdomain count','iterations_vs_subdomain_count',outDir,false,true);
    d=sortrows(T(T.n==cfg.nPlot & T.k==cfg.plotK,:),'workers');
    plotOne(d,'workers','time_pcg','Computational threads p','Solver time (s)', ...
        'IC-PCG: Parallel scalability','parallel_scalability',outDir,true,true);
    plotOne(d,'workers','mem_pcg','Computational threads p','Peak MATLAB memory (GiB)', ...
        'IC-PCG: Peak memory vs. threads','memory_vs_workers',outDir,true,true);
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
