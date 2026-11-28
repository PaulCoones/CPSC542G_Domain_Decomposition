%%%% AI Acknowledgement: AI Generated visualization script
%%%%

%{
    visualizeMySolution.m visualizes a supplied numerical solution
    of a system assembled using Lap2DTshape.m. The supplied solution is
    never overwritten. MATLAB's unpreconditioned conjugate gradient
    method provides a numerical reference for the printed error
    estimates, and a direct solve (A\b) provides the reference for the
    difference plots.

    Six subplots are produced:
        1. Three-dimensional numerical solution surface.
        2. Two-dimensional numerical solution heatmap.
        3. Three-dimensional absolute difference from the direct solve.
        4. Visualization of the overlapping subdomains.
        5. Two-dimensional source function heatmap.
        6. Two-dimensional absolute difference from the direct solve.

    Downsampling is used exclusively for visualization.
%}

function [fig,stats,uRef] = ...
    visualizeMySolution(u,A,b,I1,I2,Gamma,J1,J2, ...
                             x1,y1,x2,y2,a,n,m,c,sourceFcn, ...
                             maxPlotNodes,maxOverlapNodes,markerSize, ...
                             refTol,refMaxIter)
% Returns:
%   fig, the figure handle
%   stats, numerical residual, error, CG reference and direct solve measurements
%   uRef, the reference solution computed by MATLAB's conjugate gradient
%
% Requires:
%   u is a real finite numerical solution vector of length size(A,1)
%   A,b,I1,I2,Gamma,J1,J2 are from the same Lap2DTshape discretization
%   A is symmetric positive definite for the conjugate gradient method
%   x1,y1,x2,y2,a,n,m,c,sourceFcn are the corresponding input parameters
%   sourceFcn is defined on the domain including its exterior boundary
%
% Optional inputs:
%   maxPlotNodes (default 300), maxOverlapNodes (default 40),
%   markerSize (default 20)
%   refTol (default 1e-10), refMaxIter (default 20000)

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
if nargin < 22 || isempty(refMaxIter)
    refMaxIter = 20000;
end

validateattributes(refTol,{'numeric'}, ...
    {'real','finite','scalar','positive','<',1});
validateattributes(refMaxIter,{'numeric'}, ...
    {'real','finite','scalar','positive','integer'});

assert(isscalar(maxPlotNodes) && isfinite(maxPlotNodes) && maxPlotNodes > 0, ...
    'maxPlotNodes must be positive and finite.');
assert(isscalar(maxOverlapNodes) && isfinite(maxOverlapNodes) && maxOverlapNodes > 0, ...
    'maxOverlapNodes must be positive and finite.');
assert(isscalar(markerSize) && isfinite(markerSize) && markerSize > 0, ...
    'markerSize must be positive and finite.');

% Verify dimensions and use column vectors.
N = size(A,1);
assert(size(A,2) == N && isvector(b) && numel(b) == N, ...
    'A and b have incompatible dimensions.');
assert(isvector(u) && numel(u) == N && isreal(u) && all(isfinite(u(:))), ...
    'u must be a real finite solution vector with N entries.');
u = u(:);
b = b(:);
assert(numel(I1) == (n*x1-1)*(n*y1-1) && ...
       numel(I2) == (n*x2-1)*(n*y2-1) && ...
       numel(Gamma) == n*x2-1 && ...
       numel(I1)+numel(I2)+numel(Gamma) == N, ...
       'The geometry and index sets do not match the system dimensions.');

% -----------------------------------
% Compute the reference solution and error
% -----------------------------------

% Compute the reference using unpreconditioned conjugate gradient.
% Start from zero, independently of the supplied numerical solution.
tRef = tic;

[uRef,refFlag,refRelRes,refIter] = ...
    pcg(A,b,refTol,refMaxIter,[],[],zeros(N,1));

stats.referenceSolveTime = toc(tRef);
stats.referenceFlag = refFlag;
stats.referenceReportedRelResidual = refRelRes;
stats.referenceIterations = refIter;
stats.referenceTolerance = refTol;
stats.referenceMaxIter = refMaxIter;

% Define the signed error and its componentwise absolute value.
e = uRef-u;
absError = abs(e);
stats.numUnknowns = N;
stats.numNonzeros = nnz(A);

% Determine the residual of the supplied solution and the reference.
stats.absResidual = norm(b-A*u,2);
stats.referenceAbsResidual = norm(b-A*uRef,2);
bNorm = norm(b,2);

if bNorm > 0
    stats.relResidual = stats.absResidual/bNorm;
    stats.referenceRelResidual = stats.referenceAbsResidual/bNorm;
else
    stats.relResidual = NaN;
    stats.referenceRelResidual = NaN;
end

% Verify the true residual of the CG reference independently.
% For a zero RHS, use an absolute stopping criterion.
refScale = bNorm;

if refScale == 0
    refScale = 1;
end

stats.referenceConverged = refFlag == 0 && ...
    all(isfinite(uRef)) && ...
    stats.referenceAbsResidual <= refTol*refScale;

if ~stats.referenceConverged
    warning('visualizeMySolution:ReferenceNotConverged', ...
        ['CG reference did not meet the requested convergence checks. ' ...
         'Reported errors are differences from an approximate reference.']);
end

% All error statistics use the full vectors, not downsampled data.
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

% Determine the minimum and maximum values of the supplied solution.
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


% -----------------------------------
% Compute the direct solve for the difference plots
% -----------------------------------

% Solve the system with a sparse direct factorization. Subplots 3 and 6
% show the difference from this solve; the error statistics above, and
% their printout, keep the CG reference.
tDirect = tic;

uDirect = A\b;

stats.directSolveTime = toc(tDirect);

% Determine the componentwise absolute difference from the direct solve.
absDirectError = abs(uDirect-u);
stats.directAbsErrorInf = max(absDirectError);


% -----------------------------------
% Determine the grid dimensions
% -----------------------------------

h = 1/n;

% Determine the number of intervals in each dimension.
nx1 = n*x1;
ny1 = n*y1;
nx2 = n*x2;
ny2 = n*y2;
na = n*a;

% Determine the dimensions of the minimal bounding rectangle.
nx = nx1;
ny = ny1+ny2;

% Determine the number of interior nodes in each dimension.
Nx1 = nx1-1;
Ny1 = ny1-1;
Nx2 = nx2-1;
Ny2 = ny2-1;

% Construct coordinate vectors for the bounding rectangle,
% including the exterior boundary nodes.
x = (0:nx)*h;
y = (0:ny)*h;


% -----------------------------------
% Recover the physical solution
% -----------------------------------

% Allocate a matrix for the physical solution.
% NaN denotes a gridpoint outside the computational domain,
% which MATLAB will omit from the resulting surface plots.
U = NaN(ny+1,nx+1);

% Initialize the gridpoints belonging to each rectangular
% subdomain to the constant exterior boundary value c.
U(1:ny1+1,1:nx1+1) = c;

U(ny1+1:ny+1,na+1:na+nx2+1) = c;

% Recover the solution over the interior of subdomain 1.
% Recall that unknowns are numbered from left to right,
% and from bottom to top within each subdomain.
U(2:ny1,2:nx1) = ...
    reshape(u(I1),Nx1,Ny1).';

% Recover the solution over the interior of subdomain 2.
% Account for the horizontal offset na and vertical offset ny1.
U(ny1+2:ny,na+2:na+nx2) = ...
    reshape(u(I2),Nx2,Ny2).';

% Recover the solution along the shared interface Gamma.
U(ny1+1,na+2:na+nx2) = reshape(u(Gamma),1,[]);


% -----------------------------------
% Determine the overlapping subdomains
% -----------------------------------

% Determine which overlapping subdomain each unknown belongs to.
%
% membership(k) = 1 if k belongs exclusively to J1.
% membership(k) = 2 if k belongs exclusively to J2.
% membership(k) = 3 if k belongs to both J1 and J2.
%
% Use uint8 rather than double to reduce storage requirements.
membership = zeros(size(u),'uint8');

membership(J1) = 1;
membership(J2) = membership(J2)+uint8(2);

% Record the number of shared unknowns.
stats.numShared = nnz(membership == 3);

% Determine the requested additional physical overlap per side.
stats.overlapWidth = m*h;

% Map the subdomain memberships onto the physical grid.
% A value of 0 denotes a boundary node or a node outside
% the computational domain.
M = zeros(size(U),'uint8');

M(2:ny1,2:nx1) = ...
    reshape(membership(I1),Nx1,Ny1).';

M(ny1+2:ny,na+2:na+nx2) = ...
    reshape(membership(I2),Nx2,Ny2).';

M(ny1+1,na+2:na+nx2) = reshape(membership(Gamma),1,[]);


% -----------------------------------
% Downsample the numerical solution
% -----------------------------------

% Determine the downsampling stride.
stride = max(1,ceil(max(size(U))/maxPlotNodes));

% Explicitly retain the exterior boundaries and interface
% coordinates so that downsampling preserves the geometry.
ix = unique([1:stride:nx+1, ...
             1,na+1,na+nx2+1,nx+1]);

iy = unique([1:stride:ny+1, ...
             1,ny1+1,ny+1]);

% Construct the downsampled coordinate vectors and solution.
xPlot = x(ix);
yPlot = y(iy);

UPlot = U(iy,ix);

% Map the absolute difference from the direct solve onto the same
% physical grid. Both the supplied solution and the direct solve use the
% same Dirichlet boundary value, so the difference at exterior boundary
% nodes is zero.
E = NaN(size(U));
E(~isnan(U)) = 0;

E(2:ny1,2:nx1) = reshape(absDirectError(I1),Nx1,Ny1).';

E(ny1+2:ny,na+2:na+nx2) = ...
    reshape(absDirectError(I2),Nx2,Ny2).';

E(ny1+1,na+2:na+nx2) = reshape(absDirectError(Gamma),1,[]);

EPlot = E(iy,ix);

clear E


% -----------------------------------
% Downsample the overlapping subdomains
% -----------------------------------

% Downsample more aggressively than the numerical solution
% so that individual gridpoints remain distinguishable.
overlapStride = ...
    max(1,ceil(max(size(M))/maxOverlapNodes));

% Retain the horizontal extent of the physical domain.
ixOverlap = unique([1:overlapStride:nx+1, ...
                    1,na+1,na+2,na+nx2, ...
                    na+nx2+1,nx+1]);

% Retain the original interface and the outermost rows of
% the overlapping region, ensuring that small degrees of
% overlap are not missed during downsampling.
m1 = min(m,Ny1);
m2 = min(m,Ny2);

iyOverlap = unique([1:overlapStride:ny+1, ...
                    1,ny1+1-m1,ny1+1, ...
                    ny1+1+m2,ny+1]);

% Construct the downsampled membership matrix.
xOverlap = x(ixOverlap);
yOverlap = y(iyOverlap);

MOverlap = M(iyOverlap,ixOverlap);

% Record information regarding the downsampling.
stats.originalGridSize = size(U);
stats.solutionPlotSize = size(UPlot);
stats.overlapPlotSize = size(MOverlap);

stats.solutionStride = stride;
stats.overlapStride = overlapStride;


% -----------------------------------
% Evaluate the source function
% -----------------------------------

% Construct the downsampled coordinate matrices.
[XPlot,YPlot] = meshgrid(xPlot,yPlot);

% Allocate a matrix for the source function.
% NaN denotes a gridpoint outside the computational domain.
FPlot = NaN(size(UPlot));

% Determine which gridpoints belong to the physical domain,
% including the exterior boundary nodes.
domainMask = ~isnan(UPlot);

% Evaluate the source function over the physical domain.
% Use arrayfun so that sourceFcn need not be vectorized.
%
% Note that we evaluate sourceFcn directly rather than
% extracting the values from b, as b may additionally contain
% contributions from the exterior Dirichlet BCs.
FPlot(domainMask) = arrayfun(sourceFcn, ...
    XPlot(domainMask),YPlot(domainMask));

% Determine the minimum and maximum sampled source values.
stats.minSource = min(FPlot(domainMask));
stats.maxSource = max(FPlot(domainMask));

% Determine the maximum absolute sampled source value.
% This is used to construct symmetric color limits about zero.
maxSource = max(abs(FPlot(domainMask)));

stats.maxAbsSource = maxSource;

% Construct a diverging blue-white-red colormap.
%
% Negative source values are represented in blue.
% Zero source values are represented in white.
% Positive source values are represented in red.
sourceColors = [0.10,0.30,0.85;
                1.00,1.00,1.00;
                0.85,0.10,0.10];

sourceMap = interp1([-1,0,1],sourceColors, ...
                    linspace(-1,1,257));


% -----------------------------------
% Determine the type of domain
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
% Slightly brighter colors improve visibility on dark backgrounds.
blue   = [0.30,0.60,0.90];
green  = [0.30,0.70,0.45];
purple = [0.75,0.45,0.90];

colors = [blue;green;purple];

% Determine the exterior boundary of the physical domain.
boundaryX = [0,x1,x1,a+x2,a+x2,a,a,0,0];

boundaryY = [0,0,y1,y1,y1+y2,y1+y2,y1,y1,0];

% Construct a larger figure to improve subplot visibility.
% The figure is drawn without opening a window; save it with
% exportgraphics or savefig. The CreateFcn makes a saved .fig file
% visible again when it is opened later.
fig = figure('Position',[50,50,1700,950],'Visible','off', ...
    'CreateFcn','set(gcbo,''Visible'',''on'')');


% -----------------------------------
% Plot 1: Three-dimensional solution
% -----------------------------------

subplot(2,3,1);

surf(xPlot,yPlot,UPlot,'EdgeColor','none');

shading interp;

xlabel('x');
ylabel('y');
zlabel('u(x,y)');

title('Supplied Numerical Solution');

colormap(gca,parula);

cb = colorbar;
cb.Label.String = 'u(x,y)';

axis tight;
view(45,35);

% Use the full numerical solution to determine the color limits.
if stats.minSolution < stats.maxSolution
    clim([stats.minSolution,stats.maxSolution]);
end

set(gca,'FontSize',11);


% -----------------------------------
% Plot 2: Two-dimensional heatmap
% -----------------------------------

subplot(2,3,2);

surf(xPlot,yPlot,UPlot,'EdgeColor','none');

shading interp;

view(2);
axis equal tight;

xlabel('x');
ylabel('y');

title('Solution Heatmap');

colormap(gca,parula);

cb = colorbar;
cb.Label.String = 'u(x,y)';

% Use the same color limits as the three-dimensional surface.
if stats.minSolution < stats.maxSolution
    clim([stats.minSolution,stats.maxSolution]);
end

set(gca,'FontSize',11);


% -----------------------------------
% Plot 3: Three-dimensional absolute difference from the direct solve
% -----------------------------------

subplot(2,3,3);

surf(xPlot,yPlot,EPlot,'EdgeColor','none');

shading interp;

xlabel('x');
ylabel('y');
zlabel('|u_{direct}-u|');

title('Absolute Difference from Direct Solve (Surface)');

colormap(gca,hot(256));

cb = colorbar;
cb.Label.String = '|u_{direct}-u|';

axis tight;
view(45,35);

if stats.directAbsErrorInf > 0
    clim([0,stats.directAbsErrorInf]);
end

set(gca,'FontSize',11);


% -----------------------------------
% Plot 4: Overlapping subdomains
% -----------------------------------

subplot(2,3,4);

hold on;

% Plot the downsampled unknowns according to their
% subdomain membership.
%
% The reduced plotting resolution and increased marker size
% allow individual gridpoints to remain distinguishable.
for k = 1:3

    % Determine the physical grid indices belonging
    % to the current membership category.
    [j,i] = find(MOverlap == k);

    scatter(xOverlap(i),yOverlap(j), ...
        markerSize,colors(k,:),'filled');

end

% Plot the exterior boundary of the physical domain.
plot(boundaryX,boundaryY, ...
    'Color',[0.65,0.65,0.65], ...
    'LineWidth',1.5, ...
    'HandleVisibility','off');

% Plot the original interface Gamma.
plot([a,a+x2],[y1,y1],'--', ...
    'Color',[0.65,0.65,0.65], ...
    'LineWidth',1, ...
    'HandleVisibility','off');

axis equal tight;
box on;

xlabel('x');
ylabel('y');

title(sprintf('Overlapping Subdomains (m = %d)',m));

legend('Subdomain 1','Subdomain 2','Overlap', ...
    'Location','southoutside');

set(gca,'FontSize',11);


% -----------------------------------
% Plot 5: Source function heatmap
% -----------------------------------

subplot(2,3,5);

% Plot the source function over the physical domain.
surf(xPlot,yPlot,FPlot,'EdgeColor','none');

shading interp;

view(2);
axis equal tight;

xlabel('x');
ylabel('y');

title('Source Function f(x,y)');

% Apply the blue-white-red diverging colormap exclusively
% to the source function subplot.
colormap(gca,sourceMap);

cb = colorbar;
cb.Label.String = 'f(x,y)';

% Use symmetric color limits about zero.
% This ensures that positive and negative source values
% of equal magnitude have equal color intensity.
if maxSource > 0
    clim([-maxSource,maxSource]);
else
    clim([-1,1]);
end

hold on;

% Determine the vertical position of the boundary and
% interface lines so that they appear above the surface.
zOverlay = stats.maxSource+1e-6*max(1,maxSource);

% Plot the exterior boundary of the physical domain.
plot3(boundaryX,boundaryY, ...
    zOverlay*ones(size(boundaryX)), ...
    'Color',[0.65,0.65,0.65], ...
    'LineWidth',1.5, ...
    'HandleVisibility','off');

% Plot the original interface Gamma.
plot3([a,a+x2],[y1,y1], ...
    [zOverlay,zOverlay],'--', ...
    'Color',[0.5,0.5,0.5], ...
    'LineWidth',1, ...
    'HandleVisibility','off');

axis equal tight;
box on;

set(gca,'FontSize',11);


% -----------------------------------
% Plot 6: Two-dimensional absolute difference from the direct solve
% -----------------------------------

subplot(2,3,6);

surf(xPlot,yPlot,EPlot,'EdgeColor','none');

shading interp;

view(2);
axis equal tight;

xlabel('x');
ylabel('y');

title('Absolute Difference from Direct Solve (Heatmap)');

colormap(gca,hot(256));

cb = colorbar;
cb.Label.String = '|u_{direct}-u|';

if stats.directAbsErrorInf > 0
    clim([0,stats.directAbsErrorInf]);
end

set(gca,'FontSize',11);


% -----------------------------------
% Overall figure title
% -----------------------------------

sgtitle(sprintf('%s: Numerical Solution and Direct Solve Difference (N = %d)', ...
    domainType,stats.numUnknowns), ...
    'FontSize',16,'FontWeight','bold');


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


fprintf('\nSolver Information\n');
fprintf('----------------------------------------\n');

fprintf('Reference solve time:      %.6f seconds\n', ...
    stats.referenceSolveTime);

fprintf('Reference CG iterations:   %d\n', ...
    stats.referenceIterations);

fprintf('Reference CG flag:         %d\n', ...
    stats.referenceFlag);

fprintf('Reference CG tolerance:    %.6e\n', ...
    stats.referenceTolerance);

fprintf('Reference rel. residual:   %.6e\n', ...
    stats.referenceRelResidual);

fprintf('Reference converged:       %d\n', ...
    stats.referenceConverged);

fprintf('Absolute residual:        %.6e\n',stats.absResidual);
fprintf('Relative residual:        %.6e\n',stats.relResidual);

fprintf('Minimum solution value:   %.6e\n',stats.minSolution);
fprintf('Maximum solution value:   %.6e\n',stats.maxSolution);


fprintf('\nError Estimates (reference: MATLAB conjugate gradient)\n');
fprintf('----------------------------------------\n');

fprintf('Reference abs. residual:  %.6e\n',stats.referenceAbsResidual);
fprintf('Absolute 1-norm error:     %.6e\n',stats.absError1);
fprintf('Absolute 2-norm error:     %.6e\n',stats.absError2);
fprintf('Absolute inf-norm error:   %.6e\n',stats.absErrorInf);
fprintf('Relative 2-norm error:     %.6e\n',stats.relError2);
fprintf('Relative inf-norm error:   %.6e\n',stats.relErrorInf);
fprintf('RMSE:                      %.6e\n',stats.rmse);


fprintf('\nSubdomain Information\n');
fprintf('----------------------------------------\n');

fprintf('Subdomain 1 unknowns:     %d\n',stats.numJ1);
fprintf('Subdomain 2 unknowns:     %d\n',stats.numJ2);
fprintf('Interface unknowns:       %d\n',stats.numGamma);
fprintf('Shared unknowns:          %d\n',stats.numShared);
fprintf('Additional overlap:       %d layers\n',m);
fprintf('Requested overlap width:  %.6f\n',stats.overlapWidth);


fprintf('\nSource Function Information (Sampled)\n');
fprintf('----------------------------------------\n');

fprintf('Minimum source value:     %.6e\n',stats.minSource);
fprintf('Maximum source value:     %.6e\n',stats.maxSource);
fprintf('Maximum absolute source:  %.6e\n',stats.maxAbsSource);


fprintf('\nVisualization Information\n');
fprintf('----------------------------------------\n');

fprintf('Original grid dimensions: %d x %d\n',size(U));
fprintf('Solution plotting grid:   %d x %d\n',size(UPlot));
fprintf('Overlap plotting grid:    %d x %d\n',size(MOverlap));
fprintf('Source plotting grid:     %d x %d\n',size(FPlot));

end