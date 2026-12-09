%%%% AI Acknowledgement: AI Generated visualization script
%%%%

%{
    visualizeMySolution.m visualizes a supplied numerical solution
    of a system assembled using Construct_Tshape.m.

    The supplied numerical solution is never overwritten.

    A direct solve (A\b) provides the sole reference for all
    error statistics and difference plots.

    The driver may supply a previously computed direct reference
    to avoid unnecessarily solving the system again.

    Six subplots are produced:
        1. Three-dimensional numerical solution surface.
        2. Two-dimensional numerical solution heatmap.
        3. Three-dimensional absolute difference from the direct solve.
        4. Visualization of the overlapping subdomains.
        5. Two-dimensional source function heatmap.
        6. Two-dimensional absolute difference from the direct solve.

    Downsampling is used exclusively for visualization.

    All figures are created invisibly and can be saved
    without displaying any plot windows.
%}

function [fig,stats,uRef] = ...
    visualizeMySolution(u,A,b,I1,I2,Gamma,J1,J2, ...
                        x1,y1,x2,y2,a,n,m,c,sourceFcn, ...
                        maxPlotNodes,maxOverlapNodes,markerSize, ...
                        refTol,refMaxIter,referenceCache)

% Returns:
%   fig: invisible figure handle
%   stats: residual, error and direct reference statistics
%   uRef: direct reference solution
%
% Optional inputs:
%   maxPlotNodes: default 300
%   maxOverlapNodes: default 40
%   markerSize: default 20
%   refTol: default 1e-10, used to verify the direct residual
%   refMaxIter: retained for compatibility, no longer used
%
%   referenceCache: optional structure containing
%       uDirect: previously computed direct reference
%       directSolveTime: runtime of the direct solve
%
% If referenceCache is not supplied, compute A\b once.


% -----------------------------------
% Default parameters
% -----------------------------------

if nargin < 18 || isempty(maxPlotNodes)
    maxPlotNodes = 300;
end

if nargin < 19 || isempty(maxOverlapNodes)
    maxOverlapNodes = 40;
end

if nargin < 20 || isempty(markerSize)
    markerSize = 20;
end

if nargin < 21 || isempty(refTol)
    refTol = 1e-10;
end

if nargin < 23 || isempty(referenceCache)
    referenceCache = struct();
end


% -----------------------------------
% Verify the input parameters
% -----------------------------------

assert(isstruct(referenceCache) && isscalar(referenceCache), ...
    'referenceCache must be a scalar struct.');

validateattributes(refTol,{'numeric'}, ...
    {'real','finite','scalar','positive','<',1});

assert(isscalar(maxPlotNodes) && ...
       isfinite(maxPlotNodes) && maxPlotNodes > 0, ...
       'maxPlotNodes must be positive and finite.');

assert(isscalar(maxOverlapNodes) && ...
       isfinite(maxOverlapNodes) && maxOverlapNodes > 0, ...
       'maxOverlapNodes must be positive and finite.');

assert(isscalar(markerSize) && ...
       isfinite(markerSize) && markerSize > 0, ...
       'markerSize must be positive and finite.');

% Verify dimensions and use column vectors.
N = size(A,1);

assert(size(A,2) == N && isvector(b) && numel(b) == N, ...
    'A and b have incompatible dimensions.');

assert(isvector(u) && numel(u) == N && ...
       isreal(u) && all(isfinite(u(:))), ...
       'u must be a real finite solution vector with N entries.');

u = u(:);
b = b(:);

assert(numel(I1) == (n*x1-1)*(n*y1-1) && ...
       numel(I2) == (n*x2-1)*(n*y2-1) && ...
       numel(Gamma) == n*x2-1 && ...
       numel(I1)+numel(I2)+numel(Gamma) == N, ...
       'The geometry and index sets do not match the system dimensions.');


% -----------------------------------
% Obtain the direct reference solution
% -----------------------------------

% Reuse the direct solution from the driver when available.

if isfield(referenceCache,'uDirect')

    uRef = referenceCache.uDirect(:);

    assert(numel(uRef) == N && ...
           isreal(uRef) && all(isfinite(uRef)), ...
           'Cached direct reference must match the current system.');

    stats.directSolveTime = NaN;

    if isfield(referenceCache,'directSolveTime')

        stats.directSolveTime = referenceCache.directSolveTime;

    end

    stats.referenceDirectReused = true;

else

    % Compute the direct reference only when one is not supplied.
    tDirect = tic;

    uRef = A\b;

    stats.directSolveTime = toc(tDirect);

    stats.referenceDirectReused = false;

end

stats.referenceSolveTime = stats.directSolveTime;
stats.referenceTolerance = refTol;
stats.referenceMethod = 'Direct solve (A\b)';


% -----------------------------------
% Compute the residual and error
% -----------------------------------

% All errors are measured against the direct solution.
e = uRef-u;

absError = abs(e);

stats.numUnknowns = N;
stats.numNonzeros = nnz(A);

% Determine the true residuals.
stats.absResidual = norm(b-A*u,2);

stats.referenceAbsResidual = norm(b-A*uRef,2);

bNorm = norm(b,2);

if bNorm > 0

    stats.relResidual = stats.absResidual/bNorm;

    stats.referenceRelResidual = ...
        stats.referenceAbsResidual/bNorm;

else

    stats.relResidual = NaN;

    stats.referenceRelResidual = NaN;

end

% Verify the direct reference independently.
refScale = bNorm;

if refScale == 0
    refScale = 1;
end

stats.referenceConverged = all(isfinite(uRef)) && ...
    stats.referenceAbsResidual <= refTol*refScale;

if ~stats.referenceConverged

    warning('visualizeMySolution:ReferenceNotConverged', ...
        ['Direct reference did not meet the requested residual check. ' ...
         'Reported errors are differences from an approximate reference.']);

end

% All error statistics use the full vectors.
stats.absError1 = norm(e,1);
stats.absError2 = norm(e,2);
stats.absErrorInf = norm(e,inf);

stats.rmse = stats.absError2/sqrt(N);

stats.relError2 = NaN;
stats.relErrorInf = NaN;

if norm(uRef,2) > 0

    stats.relError2 = stats.absError2/norm(uRef,2);

end

if norm(uRef,inf) > 0

    stats.relErrorInf = stats.absErrorInf/norm(uRef,inf);

end

% Determine the minimum and maximum solution values.
stats.minSolution = min([u;c]);
stats.maxSolution = max([u;c]);

% Record the number of unknowns in each subdomain.
stats.numJ1 = numel(J1);
stats.numJ2 = numel(J2);
stats.numGamma = numel(Gamma);

% Determine the storage requirements of A.
matrixInfo = whos('A');

stats.matrixBytes = matrixInfo.bytes;
stats.matrixMB = matrixInfo.bytes/1e6;

% Use the same direct reference for the difference plots.
absDirectError = absError;

stats.directAbsErrorInf = stats.absErrorInf;


% -----------------------------------
% Determine the grid dimensions
% -----------------------------------

h = 1/n;

% Number of intervals in each dimension.
nx1 = n*x1;
ny1 = n*y1;
nx2 = n*x2;
ny2 = n*y2;
na = n*a;

% Dimensions of the minimal bounding rectangle.
nx = nx1;
ny = ny1+ny2;

% Number of interior nodes.
Nx1 = nx1-1;
Ny1 = ny1-1;
Nx2 = nx2-1;
Ny2 = ny2-1;

% Coordinate vectors including the exterior boundary.
x = (0:nx)*h;
y = (0:ny)*h;


% -----------------------------------
% Recover the physical solution
% -----------------------------------

% NaN denotes a gridpoint outside the computational domain.
U = NaN(ny+1,nx+1);

% Initialize the rectangular subdomains to the Dirichlet value.
U(1:ny1+1,1:nx1+1) = c;

U(ny1+1:ny+1,na+1:na+nx2+1) = c;

% Recover the interior solution in subdomain 1.
U(2:ny1,2:nx1) = ...
    reshape(u(I1),Nx1,Ny1).';

% Recover the interior solution in subdomain 2.
U(ny1+2:ny,na+2:na+nx2) = ...
    reshape(u(I2),Nx2,Ny2).';

% Recover the solution along the interface.
U(ny1+1,na+2:na+nx2) = ...
    reshape(u(Gamma),1,[]);


% -----------------------------------
% Determine the overlapping subdomains
% -----------------------------------

% membership(k) = 1: exclusively in J1
% membership(k) = 2: exclusively in J2
% membership(k) = 3: belongs to both J1 and J2

membership = zeros(size(u),'uint8');

membership(J1) = 1;

membership(J2) = membership(J2)+uint8(2);

stats.numShared = nnz(membership == 3);

stats.overlapWidth = m*h;

% Map the memberships onto the physical grid.
M = zeros(size(U),'uint8');

M(2:ny1,2:nx1) = ...
    reshape(membership(I1),Nx1,Ny1).';

M(ny1+2:ny,na+2:na+nx2) = ...
    reshape(membership(I2),Nx2,Ny2).';

M(ny1+1,na+2:na+nx2) = ...
    reshape(membership(Gamma),1,[]);


% -----------------------------------
% Downsample the numerical solution
% -----------------------------------

stride = max(1,ceil(max(size(U))/maxPlotNodes));

% Retain exterior boundaries and the original interface.
ix = unique([1:stride:nx+1, ...
             1,na+1,na+nx2+1,nx+1]);

iy = unique([1:stride:ny+1, ...
             1,ny1+1,ny+1]);

xPlot = x(ix);

yPlot = y(iy);

UPlot = U(iy,ix);


% -----------------------------------
% Recover the physical error
% -----------------------------------

% The numerical and direct solutions have the same
% Dirichlet boundary value, so the boundary error is zero.

E = NaN(size(U));

E(~isnan(U)) = 0;

E(2:ny1,2:nx1) = ...
    reshape(absDirectError(I1),Nx1,Ny1).';

E(ny1+2:ny,na+2:na+nx2) = ...
    reshape(absDirectError(I2),Nx2,Ny2).';

E(ny1+1,na+2:na+nx2) = ...
    reshape(absDirectError(Gamma),1,[]);

EPlot = E(iy,ix);

clear E


% -----------------------------------
% Downsample the overlapping subdomains
% -----------------------------------

overlapStride = ...
    max(1,ceil(max(size(M))/maxOverlapNodes));

% Retain the horizontal extent of the domain.
ixOverlap = unique([1:overlapStride:nx+1, ...
                    1,na+1,na+2,na+nx2, ...
                    na+nx2+1,nx+1]);

% Retain the original interface and the outermost
% rows of the overlapping region.
m1 = min(m,Ny1);

m2 = min(m,Ny2);

iyOverlap = unique([1:overlapStride:ny+1, ...
                    1,ny1+1-m1,ny1+1, ...
                    ny1+1+m2,ny+1]);

xOverlap = x(ixOverlap);

yOverlap = y(iyOverlap);

MOverlap = M(iyOverlap,ixOverlap);

% Record the downsampling information.
stats.originalGridSize = size(U);
stats.solutionPlotSize = size(UPlot);
stats.overlapPlotSize = size(MOverlap);

stats.solutionStride = stride;
stats.overlapStride = overlapStride;


% -----------------------------------
% Evaluate the source function
% -----------------------------------

[XPlot,YPlot] = meshgrid(xPlot,yPlot);

FPlot = NaN(size(UPlot));

domainMask = ~isnan(UPlot);

% Evaluate the source function directly, as b may also
% contain contributions from exterior Dirichlet BCs.
FPlot(domainMask) = arrayfun(sourceFcn, ...
    XPlot(domainMask),YPlot(domainMask));

stats.minSource = min(FPlot(domainMask));
stats.maxSource = max(FPlot(domainMask));

maxSource = max(abs(FPlot(domainMask)));

stats.maxAbsSource = maxSource;

% Construct a diverging blue-white-red colormap.
sourceColors = [0.10,0.30,0.85;
                1.00,1.00,1.00;
                0.85,0.10,0.10];

sourceMap = interp1([-1,0,1],sourceColors, ...
                    linspace(-1,1,257));


% -----------------------------------
% Determine the domain type
% -----------------------------------

if x2 == x1

    domainType = 'Rectangular Domain';

elseif a == 0

    domainType = 'Left L-shaped Domain';

elseif a+x2 == x1

    domainType = 'Right L-shaped Domain';

elseif 2*a+x2 == x1

    domainType = 'Symmetric T-shaped Domain';

else

    domainType = 'Asymmetric T-shaped Domain';

end

stats.domainType = domainType;


% -----------------------------------
% Configure the visualization
% -----------------------------------

% Colors for the overlapping subdomains.
blue   = [0.30,0.60,0.90];
green  = [0.30,0.70,0.45];
purple = [0.75,0.45,0.90];

colors = [blue;green;purple];

% Determine the exterior boundary of the physical domain.
boundaryX = [0,x1,x1,a+x2,a+x2,a,a,0,0];

boundaryY = [0,0,y1,y1,y1+y2,y1+y2,y1,y1,0];

% Create an invisible figure.
% No CreateFcn callback is used to change its visibility.

fig = figure( ...
    'Position',[50,50,1700,950], ...
    'Visible','off', ...
    'Name','Numerical Solution');


% -----------------------------------
% Plot 1: Three-dimensional solution
% -----------------------------------

ax1 = subplot(2,3,1,'Parent',fig);

surf(ax1,xPlot,yPlot,UPlot,'EdgeColor','none');

shading(ax1,'interp');

xlabel(ax1,'x');
ylabel(ax1,'y');
zlabel(ax1,'u(x,y)');

title(ax1,'Supplied Numerical Solution');

colormap(ax1,parula);

cb = colorbar(ax1);

cb.Label.String = 'u(x,y)';

axis(ax1,'tight');

view(ax1,45,35);

% Use the full numerical solution for the color limits.
if stats.minSolution < stats.maxSolution

    clim(ax1,[stats.minSolution,stats.maxSolution]);

end

set(ax1,'FontSize',11);


% -----------------------------------
% Plot 2: Two-dimensional heatmap
% -----------------------------------

ax2 = subplot(2,3,2,'Parent',fig);

surf(ax2,xPlot,yPlot,UPlot,'EdgeColor','none');

shading(ax2,'interp');

view(ax2,2);

axis(ax2,'equal');
axis(ax2,'tight');

xlabel(ax2,'x');
ylabel(ax2,'y');

title(ax2,'Solution Heatmap');

colormap(ax2,parula);

cb = colorbar(ax2);

cb.Label.String = 'u(x,y)';

if stats.minSolution < stats.maxSolution

    clim(ax2,[stats.minSolution,stats.maxSolution]);

end

set(ax2,'FontSize',11);


% -----------------------------------
% Plot 3: Three-dimensional absolute
% difference from the direct solve
% -----------------------------------

ax3 = subplot(2,3,3,'Parent',fig);

surf(ax3,xPlot,yPlot,EPlot,'EdgeColor','none');

shading(ax3,'interp');

xlabel(ax3,'x');
ylabel(ax3,'y');
zlabel(ax3,'|u_{direct}-u|');

title(ax3,'Absolute Difference from Direct Solve (Surface)');

colormap(ax3,hot(256));

cb = colorbar(ax3);

cb.Label.String = '|u_{direct}-u|';

axis(ax3,'tight');

view(ax3,45,35);

if stats.directAbsErrorInf > 0

    clim(ax3,[0,stats.directAbsErrorInf]);

end

set(ax3,'FontSize',11);


% -----------------------------------
% Plot 4: Overlapping subdomains
% -----------------------------------

ax4 = subplot(2,3,4,'Parent',fig);

hold(ax4,'on');

% Plot the downsampled unknowns according to membership.
for k = 1:3

    [j,i] = find(MOverlap == k);

    scatter(ax4,xOverlap(i),yOverlap(j), ...
        markerSize,colors(k,:),'filled');

end

% Exterior boundary.
plot(ax4,boundaryX,boundaryY, ...
    'Color',[0.65,0.65,0.65], ...
    'LineWidth',1.5, ...
    'HandleVisibility','off');

% Original interface Gamma.
plot(ax4,[a,a+x2],[y1,y1],'--', ...
    'Color',[0.65,0.65,0.65], ...
    'LineWidth',1, ...
    'HandleVisibility','off');

axis(ax4,'equal');
axis(ax4,'tight');

box(ax4,'on');

xlabel(ax4,'x');
ylabel(ax4,'y');

title(ax4,sprintf('Overlapping Subdomains (m = %d)',m));

legend(ax4,'Subdomain 1','Subdomain 2','Overlap', ...
    'Location','southoutside');

set(ax4,'FontSize',11);


% -----------------------------------
% Plot 5: Source function heatmap
% -----------------------------------

ax5 = subplot(2,3,5,'Parent',fig);

surf(ax5,xPlot,yPlot,FPlot,'EdgeColor','none');

shading(ax5,'interp');

view(ax5,2);

axis(ax5,'equal');
axis(ax5,'tight');

xlabel(ax5,'x');
ylabel(ax5,'y');

title(ax5,'Source Function f(x,y)');

colormap(ax5,sourceMap);

cb = colorbar(ax5);

cb.Label.String = 'f(x,y)';

% Use symmetric color limits about zero.
if maxSource > 0

    clim(ax5,[-maxSource,maxSource]);

else

    clim(ax5,[-1,1]);

end

hold(ax5,'on');

% Place the exterior boundary and interface above the surface.
zOverlay = stats.maxSource+1e-6*max(1,maxSource);

plot3(ax5,boundaryX,boundaryY, ...
    zOverlay*ones(size(boundaryX)), ...
    'Color',[0.65,0.65,0.65], ...
    'LineWidth',1.5, ...
    'HandleVisibility','off');

plot3(ax5,[a,a+x2],[y1,y1], ...
    [zOverlay,zOverlay],'--', ...
    'Color',[0.5,0.5,0.5], ...
    'LineWidth',1, ...
    'HandleVisibility','off');

axis(ax5,'equal');
axis(ax5,'tight');

box(ax5,'on');

set(ax5,'FontSize',11);


% -----------------------------------
% Plot 6: Two-dimensional absolute
% difference from the direct solve
% -----------------------------------

ax6 = subplot(2,3,6,'Parent',fig);

surf(ax6,xPlot,yPlot,EPlot,'EdgeColor','none');

shading(ax6,'interp');

view(ax6,2);

axis(ax6,'equal');
axis(ax6,'tight');

xlabel(ax6,'x');
ylabel(ax6,'y');

title(ax6,'Absolute Difference from Direct Solve (Heatmap)');

colormap(ax6,hot(256));

cb = colorbar(ax6);

cb.Label.String = '|u_{direct}-u|';

if stats.directAbsErrorInf > 0

    clim(ax6,[0,stats.directAbsErrorInf]);

end

set(ax6,'FontSize',11);


% -----------------------------------
% Overall figure title
% -----------------------------------

sgtitle(fig,sprintf( ...
    '%s: Numerical Solution and Direct Solve Difference (N = %d)', ...
    domainType,stats.numUnknowns), ...
    'FontSize',16,'FontWeight','bold');

% Ensure that the figure remains invisible.
set(fig,'Visible','off');

% Render graphics without opening a plot window.
drawnow;


% -----------------------------------
% Display numerical information
% -----------------------------------

fprintf('\n%s\n',domainType);

fprintf('----------------------------------------\n');

fprintf('Mesh resolution:          %d\n',n);

fprintf('Mesh spacing:             %.6e\n',h);

fprintf('Number of unknowns:       %d\n',stats.numUnknowns);

fprintf('Number of nonzeros:       %d\n',stats.numNonzeros);

fprintf('Matrix storage:           %.4f MB\n',stats.matrixMB);


% -----------------------------------
% Solver information
% -----------------------------------

fprintf('\nSolver Information\n');

fprintf('----------------------------------------\n');

fprintf('Reference solve time:      %.6f seconds\n', ...
    stats.referenceSolveTime);

if stats.referenceDirectReused

    fprintf('Direct reference reused from this case.\n');

end

fprintf('Direct reference tolerance: %.6e\n', ...
    stats.referenceTolerance);

fprintf('Reference rel. residual:   %.6e\n', ...
    stats.referenceRelResidual);

fprintf('Reference residual check:  %d\n', ...
    stats.referenceConverged);

fprintf('Absolute residual:         %.6e\n', ...
    stats.absResidual);

fprintf('Relative residual:         %.6e\n', ...
    stats.relResidual);

fprintf('Minimum solution value:    %.6e\n', ...
    stats.minSolution);

fprintf('Maximum solution value:    %.6e\n', ...
    stats.maxSolution);


% -----------------------------------
% Error estimates relative to A\b
% -----------------------------------

fprintf('\nError Estimates (reference: direct solve)\n');

fprintf('----------------------------------------\n');

fprintf('Reference abs. residual:   %.6e\n', ...
    stats.referenceAbsResidual);

fprintf('Absolute 1-norm error:     %.6e\n', ...
    stats.absError1);

fprintf('Absolute 2-norm error:     %.6e\n', ...
    stats.absError2);

fprintf('Absolute inf-norm error:   %.6e\n', ...
    stats.absErrorInf);

fprintf('Relative 2-norm error:     %.6e\n', ...
    stats.relError2);

fprintf('Relative inf-norm error:   %.6e\n', ...
    stats.relErrorInf);

fprintf('RMSE:                      %.6e\n', ...
    stats.rmse);


% -----------------------------------
% Subdomain information
% -----------------------------------

fprintf('\nSubdomain Information\n');

fprintf('----------------------------------------\n');

fprintf('Subdomain 1 unknowns:      %d\n', ...
    stats.numJ1);

fprintf('Subdomain 2 unknowns:      %d\n', ...
    stats.numJ2);

fprintf('Interface unknowns:        %d\n', ...
    stats.numGamma);

fprintf('Shared unknowns:           %d\n', ...
    stats.numShared);

fprintf('Additional overlap:        %d layers\n',m);

fprintf('Requested overlap width:   %.6f\n', ...
    stats.overlapWidth);


% -----------------------------------
% Source function information
% -----------------------------------

fprintf('\nSource Function Information (Sampled)\n');

fprintf('----------------------------------------\n');

fprintf('Minimum source value:      %.6e\n', ...
    stats.minSource);

fprintf('Maximum source value:      %.6e\n', ...
    stats.maxSource);

fprintf('Maximum absolute source:   %.6e\n', ...
    stats.maxAbsSource);


% -----------------------------------
% Visualization information
% -----------------------------------

fprintf('\nVisualization Information\n');

fprintf('----------------------------------------\n');

fprintf('Original grid dimensions:  %d x %d\n',size(U));

fprintf('Solution plotting grid:    %d x %d\n',size(UPlot));

fprintf('Overlap plotting grid:     %d x %d\n',size(MOverlap));

fprintf('Source plotting grid:      %d x %d\n',size(FPlot));

end