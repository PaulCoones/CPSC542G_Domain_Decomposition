function PlotICHOLComparison(meshOldFile,rectOldFile,meshICFile,rectICFile,outDir)
% Replot the original four presentation comparisons, replacing only IC-PCG.
% AI acknowledgement: created in part with ChatGPT.
% Pass the old benchmark CSVs and the new IC-only SUMMARY CSVs (not attempts).
% For example:
% PlotICHOLComparison('final_mesh(1).csv','find_optimal_num_subdomains(1).csv', ...
%   'DD results/.../final_mesh_ICHOL.csv', ...
%   'DD results/.../find_optimal_num_subdomains_ICHOL.csv')
% This function does not solve any systems or edit the original CSVs.
if nargin<5
    outDir=fullfile(pwd,'DD results',['ICHOL_comparison_plots_' ...
        char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
end
assert(~isfolder(outDir),'Output directory already exists. Choose a new directory.');
mkdir(outDir);
oldMesh=readtable(meshOldFile,'TextType','string');
oldRect=readtable(rectOldFile,'TextType','string');
newMesh=readtable(meshICFile,'TextType','string');
newRect=readtable(rectICFile,'TextType','string');
validateIC(newMesh,meshICFile); validateIC(newRect,rectICFile);
% Match all identifying fields, including the original overlap metadata.
keys={'n','k','N','NC','m','study','workers','c','cgTol'};
mesh=replaceIC(oldMesh,newMesh,keys);
rect=replaceIC(oldRect,newRect,keys);
% The two mesh plots in the presentation use fixed physical overlap.
d=sortrows(mesh(mesh.study==1,:),'N');
comparisonPlot(d,'N','time','Number of unknowns N','Solver time (s)', ...
    'Experiment I: Runtime with increasing problem size','01_mesh_runtime',outDir,true,true);
comparisonPlot(d,'N','iters','Number of unknowns N','Sweeps / CG iterations', ...
    'Experiment I: Sweeps and iterations vs. problem size','02_mesh_counts',outDir,true,true);
% Supplemental fixed-layer versions from the same two sets of runs.
d=sortrows(mesh(mesh.study==2,:),'N');
comparisonPlot(d,'N','time','Number of unknowns N','Solver time (s)', ...
    'Experiment I: Runtime, fixed overlap (m=2)','01_mesh_runtime_m2',outDir,true,true);
comparisonPlot(d,'N','iters','Number of unknowns N','Sweeps / CG iterations', ...
    'Experiment I: Convergence, fixed overlap (m=2)','02_mesh_counts_m2',outDir,true,true);
d=sortrows(rect(rect.n==128 & rect.workers==2 & ismember(rect.k,[4 9 16 36]),:),'k');
comparisonPlot(d,'k','iters','Number of subdomains K','Sweeps / CG iterations', ...
    'Experiment IV: Sweeps and iterations vs. subdomain count','05_subdomain_counts',outDir,false,true);
d=sortrows(rect(rect.n==128 & rect.k==36,:),'workers');
comparisonPlot(d,'workers','time','Computational threads / workers p','Solver time (s)', ...
    'Experiment V: Parallel scalability','06_strong_scaling',outDir,true,true);
fprintf('Comparison plots saved to %s\n',outDir);
end

function validateIC(t,path)
if all(ismember({'droptol','ordering'},t.Properties.VariableNames))
    assert(all(t.droptol==7e-5) && all(strcmpi(t.ordering,'Cartesian')), ...
        'Expected Cartesian ICT with droptol=7e-5.');
else
    % The primary CSV exactly matches the old schema. Provenance lives in
    % the companion summary_details.csv, kept in the same run folder.
    sidecar=fullfile(fileparts(path),'summary_details.csv');
    assert(isfile(sidecar),'Keep summary_details.csv beside the new benchmark CSV.');
    d=readtable(sidecar,'TextType','string');
    assert(all(d.droptol==7e-5) && all(strcmpi(d.ordering,'Cartesian')), ...
        'Expected Cartesian ICT with droptol=7e-5.');
    keys={'n','k','N','NC','m','study','workers','c','cgTol'};
    assert(height(d)==height(t) && all(ismember(t{:,keys},d{:,keys},'rows')), ...
        'Summary details do not match this CSV.');
end
end

function d=replaceIC(old,new,keys)
% Retain only plotting data, never mix old error or memory data with new runs.
fields={'time_pcg','iters_pcg','status_pcg'};
[found,loc]=ismember(old{:,keys},new{:,keys},'rows');
assert(size(unique(new{:,keys},'rows'),1)==height(new),'Duplicate IC summary keys. Use the summary CSV.');
tags={'pcg','Substructuring','multSchwarz','addSchwarz','ASpcg'};
cols=keys;
for i=1:numel(tags)
    cols=[cols,{['time_' tags{i}],['iters_' tags{i}],['status_' tags{i}]}]; %#ok<AGROW>
end
d=old(:,cols);
for i=1:numel(fields)
    f=fields{i}; values=nan(height(d),1); incoming=new.(f);
    values(found)=incoming(loc(found)); d.(f)=values;
end
d.ic_matched=found;
% Missing measurements stay NaN; never fall back to the old baseline.
end

function comparisonPlot(d,xcol,metric,xlab,ylab,ttl,name,outDir,logx,logy)
if isempty(d), return; end
fig=figure('Visible','off','Color','w','Position',[100 100 1000 620]);
cleanup=onCleanup(@() close(fig)); %#ok<NASGU>
ax=axes(fig); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
tags={'pcg','Substructuring','multSchwarz','addSchwarz','ASpcg'};
labels={'IC-PCG (Cartesian, 7e-5)','Substructuring','MS','AS','AS-PCG'};
colors=[64 64 64;31 95 168;42 154 102;160 131 219;204 111 20]/255;
markers={'x','s','o','^','d'}; styles={'--','-','-','-','-'};
x=d.(xcol);
for j=1:numel(tags)
    y=d.([metric '_' tags{j}]); status=d.(['status_' tags{j}]);
    ok=status==1 & isfinite(y) & (~logy | y>0);
    bad=status~=1 & isfinite(y) & (~logy | y>0);
    yg=y; yg(~ok)=NaN;
    plot(ax,x,yg,'LineStyle',styles{j},'Marker',markers{j},'Color',colors(j,:), ...
        'LineWidth',1.5,'MarkerSize',6,'MarkerFaceColor',colors(j,:), ...
        'DisplayName',labels{j});
    if any(bad)
        plot(ax,x(bad),y(bad),'LineStyle','none','Marker','o','Color',colors(j,:), ...
            'MarkerFaceColor','none','MarkerSize',8,'HandleVisibility','off');
    end
end
if logx, set(ax,'XScale','log'); end
if logy, set(ax,'YScale','log'); end
if ~strcmp(xcol,'N'), xticks(ax,unique(x)); end
xlabel(ax,xlab); ylabel(ax,ylab); title(ax,ttl);
legend(ax,'Location','best'); set(ax,'FontSize',11);
subtitle(ax,'Open circles: unsuccessful solves. Missing IC values are omitted.');
exportgraphics(fig,fullfile(outDir,[name '.pdf']),'ContentType','vector');
exportgraphics(fig,fullfile(outDir,[name '.png']),'Resolution',200);
savefig(fig,fullfile(outDir,[name '.fig']));
writetable(d,fullfile(outDir,[name '_plot_data.csv']));
end
