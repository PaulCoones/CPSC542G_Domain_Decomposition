%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%    AI ACKNOWLEDGEMENT     %%%
%%%    ------------------     %%%
%%%  CREATED IN PART THROUGH  %%%
%%%    THE COMBINED USE OF    %%%
%%%    CLAUDE AND CHATGPT     %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Benchmark_ICHOL_DropTol(quickTest)
% Compare IC-PCG in block-arrowhead and Cartesian orderings on the
% standard T-shaped Poisson domain, using the same A and b up to permutation.
% Requires Construct_Tshape.m and Construct_gaussSource.m on the MATLAB path.
% Run Benchmark_ICHOL_DropTol(true) for a smoke test or Benchmark_ICHOL_DropTol
% for the full run. K=2 is fixed by the two rectangles of the T-shape.
if nargin < 1, quickTest = false; end

% Settings (edit here)
x1 = 4; y1 = 2;
x2 = 2; y2 = 2;
a = 1;
nList = [512];                 % use [256 512] for a mesh refinement study
K = 2;                         % fixed two-subdomain T-shape
m = 0;                         % overlap does not change A or b
dropList = [5e-5 7e-5 1e-4 1.5e-4 2e-4];
nRepeats = 2;
threads = 4;
cgTol = 1e-8;
maxIter = 3000;
c = 0;
peak = 1; width = 1;
assert(exist('Construct_gaussSource','file')==2, 'Missing Construct_gaussSource.m');
assert(exist('Construct_Tshape','file')==2, 'Missing Construct_Tshape.m');
f = Construct_gaussSource(x1/2,y1,peak,width);
if quickTest
    nList = [8];
    dropList = [7e-5 1e-4];
    nRepeats = 1;
end

% Do not start a parallel pool. IC-PCG uses MATLAB's computational threads.
oldThreads = maxNumCompThreads(threads);
cleanupThreads = onCleanup(@() maxNumCompThreads(oldThreads)); %#ok<NASGU>
threads = maxNumCompThreads;

% Each run gets a new directory. Never overwrite the original experiments.
outDir = fullfile(pwd,'DD results', ...
    ['IC_ordering_Tshape_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(outDir),'Output directory already exists.');
mkdir(outDir);
diary(fullfile(outDir,'run_log.txt'));
cleanupDiary = onCleanup(@() diary('off')); %#ok<NASGU>
save(fullfile(outDir,'settings.mat'),'x1','y1','x2','y2','a','nList','K','m', ...
    'dropList','nRepeats','threads','cgTol','maxIter','c','peak','width','quickTest');

% Warm up the exact code paths, outside timed measurements.
[Aw,bw,I1w,I2w,Gw] = Construct_Tshape(x1,y1,x2,y2,a,4,f,c,m);
pw = [I1w(:); Gw(:); I2w(:)];
Lw = ichol(Aw,struct('type','ict','droptol',1e-3));
pcg(Aw,bw,cgTol,maxIter,Lw,Lw');
clear Lw
Aw = Aw(pw,pw); bw = bw(pw);
Lw = ichol(Aw,struct('type','ict','droptol',1e-3));
pcg(Aw,bw,cgTol,maxIter,Lw,Lw');
clear Aw bw Lw I1w I2w Gw pw

fprintf('Results: %s\n',outDir);
fprintf('Geometry: standard T-shape | K=%d | m=%d\n',K,m);
fprintf('Threads: %d | PCG tolerance: %.1e | Repetitions: %d\n', ...
    threads,cgTol,nRepeats);
fprintf('Planned attempts: %d\n',2*numel(nList)*numel(dropList)*nRepeats);

results = table();
summary = table();
% Reproducible order of tests to reduce systematic warm-up/timing bias.
stream = RandStream('mt19937ar','Seed',542);
for n = nList
    [A,b,I1,I2,Gamma] = Construct_Tshape(x1,y1,x2,y2,a,n,f,c,m);
    N = size(A,1);
    % Within I1 and I2, Construct_Tshape already uses x-fastest numbering.
    % The Cartesian order is therefore bottom rows, interface, top rows.
    % p maps Cartesian index -> original block-arrowhead index.
    p = [I1(:); Gamma(:); I2(:)];
    Nx1 = x1*n-1; Ny1 = y1*n-1;
    Nx2 = x2*n-1; Ny2 = y2*n-1;
    assert(N == Nx1*Ny1 + Nx2*Ny2 + Nx2, 'Unexpected number of unknowns.');
    assert(numel(I1)==Nx1*Ny1 && numel(I2)==Nx2*Ny2 && ...
        numel(Gamma)==Nx2, 'Unexpected subdomain sizes.');
    assert(numel(p)==N && isequal(sort(p),(1:N)'), 'Invalid grid permutation.');
    connections = (Nx1-1)*Ny1 + Nx1*(Ny1-1) + ...
        (Nx2-1)*Ny2 + Nx2*(Ny2-1) + (Nx2-1) + 2*Nx2;
    assert(nnz(A)==N+2*connections, 'Unexpected stencil size.');
    % Measure the matrix/RHS permutation separately, as in the square study.
    t = tic;
    Ag = A(p,p);
    bg = b(p);
    reorderSeconds = toc(t);
    fprintf('\nn=%d | K=%d | N=%d | reorder=%.3fs\n',n,K,N,reorderSeconds);

    % Test each drop tolerance in BOTH orderings in every repetition.
    [id,io] = ndgrid(1:numel(dropList),1:2);
    combos = [id(:),io(:)];
    for rep = 1:nRepeats
        order = randperm(stream,size(combos,1));
        for j = order
            drop = dropList(combos(j,1));
            grid = combos(j,2)==2;
            if grid
                name = "Cartesian";
                B = Ag; rhs = bg; tPerm = reorderSeconds;
            else
                name = "Arrowhead";
                B = A; rhs = b; tPerm = 0;
            end
            setup = NaN; solve = NaN; total = NaN;
            factorNNZ = NaN; factorMiB = NaN; fillRatio = NaN;
            flag = NaN; relres = NaN; iter = NaN; trueRes = NaN;
            status = "Error"; message = "";
            try
                opts = struct('type','ict','droptol',drop);
                t = tic;
                L = ichol(B,opts);
                U = L';         % include transpose preparation in setup
                setup = toc(t);
                factorNNZ = nnz(L);
                info = whos('L');
                factorMiB = info.bytes/2^20;
                fillRatio = factorNNZ/((nnz(B)+N)/2);
                t = tic;
                [x,flag,relres,iter] = pcg(B,rhs,cgTol,maxIter,L,U,zeros(N,1));
                solve = toc(t);
                total = setup+solve;
                % Recover the original numbering, then independently
                % recompute the true residual using the original A,b.
                if grid
                    u = zeros(N,1); u(p) = x;
                else
                    u = x;
                end
                trueRes = norm(b-A*u)/norm(b);
                if flag==0 && trueRes<=cgTol
                    status = "Converged";
                elseif flag==0
                    status = "True residual above tolerance";
                else
                    status = "PCG flag " + string(flag);
                end
            catch ME
                message = string(ME.message);
                fprintf(2,'Error: %s\n',ME.message);
            end
            clear L U x u B rhs info
            row = table(n,K,N,threads,drop,name,rep,setup,solve,total, ...
                tPerm,total+tPerm,factorNNZ,factorMiB,fillRatio,iter,flag, ...
                relres,trueRes,status,message,'VariableNames', ...
                {'n','K','N','threads','droptol','ordering','repeat', ...
                'setup_s','pcg_s','total_s','reorder_s','totalWithReorder_s', ...
                'nnz_L','L_MiB','fill_ratio','iterations','flag', ...
                'pcg_relres','true_relres','status','message'});
            results = [results;row]; %#ok<AGROW>
            % Checkpoint every attempt, including failures.
            writetable(results,fullfile(outDir,'attempts.csv'));
            fprintf('%-9s drop=%8.1e rep=%d | setup=%8.3f solve=%8.3f total=%8.3f | iter=%5g nnz(L)=%10g | res=%.3e | %s\n', ...
                char(name),drop,rep,setup,solve,total,iter,factorNNZ,trueRes,char(status));
        end
    end
    clear A Ag b bg p I1 I2 Gamma
    summary = summarizeAttempts(results);
    writetable(summary,fullfile(outDir,'summary.csv'));
    writetable(compareOrderings(summary),fullfile(outDir,'comparison.csv'));
end
fprintf('\nCompleted. Results saved in %s\n',outDir);
end

function S = summarizeAttempts(T)
% Only successfully converged attempts contribute to performance summaries.
% Keep diagnostics for failed runs in attempts.csv.
[G,n,K,N,threads,drop,ordering] = findgroups(T.n,T.K,T.N,T.threads,T.droptol,T.ordering);
S = table();
for g = 1:numel(n)
    R = T(G==g,:);
    ok = R.status=="Converged";
    C = R(ok,:);
    best = NaN; med = NaN; sd = NaN; setup = NaN; solve = NaN;
    incReorder = NaN; it = NaN; nz = NaN; mem = NaN; res = NaN;
    if ~isempty(C)
        [best,j] = min(C.total_s);
        med = median(C.total_s);
        sd = std(C.total_s);
        % All these metrics refer to the same fastest successful attempt.
        setup = C.setup_s(j); solve = C.pcg_s(j);
        incReorder = C.totalWithReorder_s(j);
        it = C.iterations(j); nz = C.nnz_L(j);
        mem = C.L_MiB(j); res = C.true_relres(j);
    end
    row = table(n(g),K(g),N(g),threads(g),drop(g),ordering(g),height(R), ...
        nnz(ok),best,med,sd,setup,solve,incReorder,it,nz,mem,res, ...
        'VariableNames',{'n','K','N','threads','droptol','ordering', ...
        'attempts','converged','best_total_s','median_total_s','std_total_s', ...
        'best_setup_s','best_pcg_s','best_totalWithReorder_s','best_iterations', ...
        'best_nnz_L','best_L_MiB','best_true_relres'});
    S = [S;row]; %#ok<AGROW>
end
end

function P = compareOrderings(S)
% One row per (n,K,drop). Speedup > 1 favours Cartesian ordering.
a = S(S.ordering=="Arrowhead",:);
g = S(S.ordering=="Cartesian",:);
keys = {'n','K','N','threads','droptol'};
a = sortrows(a,keys);
g = sortrows(g,keys);
assert(isequal(a(:,keys),g(:,keys)), 'Ordering summaries are not aligned.');
P = a(:,keys);
P.arrow_converged = a.converged;
P.grid_converged = g.converged;
P.arrow_iterations = a.best_iterations;
P.grid_iterations = g.best_iterations;
P.arrow_nnz_L = a.best_nnz_L;
P.grid_nnz_L = g.best_nnz_L;
P.arrow_best_s = a.best_total_s;
P.grid_best_s = g.best_total_s;
P.arrow_median_s = a.median_total_s;
P.grid_median_s = g.median_total_s;
P.grid_best_with_reorder_s = g.best_totalWithReorder_s;
P.speedup_best = a.best_total_s./g.best_total_s;
P.speedup_median = a.median_total_s./g.median_total_s;
P.speedup_with_reorder = a.best_total_s./g.best_totalWithReorder_s;
end
