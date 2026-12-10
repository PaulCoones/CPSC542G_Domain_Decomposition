%{
    Construct_kRectangles.m provides a function for discretizing Poisson's equation
    subject to a source and under constant Dirichlet boundary conditions (BCs)
    u = c along all exterior boundaries of the domain.
    The domain of interest is rectangular, consisting of k equally sized
    rectangular subdomains, on which we apply (uniform & centered) finite
    differences using a 5-point stencil, producing a sparse matrix A and
    source vector b to be solved elsewhere.
%}

function [A, b, Ik, Gamma, Jk, gridInds] = ...
                Construct_kRectangles(x, y, k, n, sourceFcn, c, m, nRows)
% [A, b, Ik, Gamma, Jk, gridInds] = ...
%               Construct_kRectangles(x, y, k, n, sourceFcn, c, m, nRows)
%   Returns the sparse finite-difference matrix A and source vector b
%   corresponding to the discretization of Poisson's equation on a
%   specified rectangular domain with:
%   Domain: [0, nCols*x] x [0, nRows*y], where nCols := k/nRows.
%   Each of the k subdomains is a rectangle with dimensions x times y.
%   Subject to constant Dirichlet BCs with value c, and using uniform grid
%   spacing h = 1/n. The degree of overlap between the subdomains is
%   quantified by m, where m = 0 implies no subdomain extends into the
%   interior of another.
% Returns:
%   A, a real symmetric positive definite N x N sparse finite-difference matrix
%       arising from a 5-point stencil
%   b, a real N x 1 source vector
%   Ik, a 1 x k cell array containing the global indices of the interior
%       unknowns for each NONOVERLAPPING subdomain. Ex) Ik{p} contains
%       the global indices of the nonoverlapping interior unknowns for
%       subdomain p.
%   Gamma, the global indices of the (shared) interface unknowns.
%   Jk, a 1 x k cell array containing the global indices of the OVERLAPPING
%       unknowns for each subdomain. Ex) Jk{p} contains the global indices of 
%       OVERLAPPING unknown for subdomain p.
%   gridInds, an Nx x Ny matrix containing the global indices of the
%       unknowns, where gridInds(i, j) corresponds to (i*h, j*h)
% Requires: x, y are real positive integers
%           k, n, nRows are real positive integers, with k divisible by nRows
%           sourceFcn is a function handle taking coordinates (x,y)
%           c is a real scalar representing the exterior boundary value
%           m is a real nonnegative integer
% -----------------------------------
% Example Input:
%   sourceFcn = @(x,y) x+y;
%   [A,b,Ik,Gamma,Jk,gridInds] = ...
%       Construct_kRectangles(2,1,6,2,sourceFcn,1,1,2);
%
% Note that for this Example Input:
%   Global domain: [0,6] x [0,2].
%   Subdomains: 2 rows and 3 columns, each with dimensions 2 by 1.
%   Uniform grid spacing h = 1/2.
%   Source function f(x,y) = x+y.
%   Exterior Dirichlet BCs u = 1.
%   Degree of overlap m = 1.
%
% Example Output:
%   A, a sparse 33 x 33 matrix with 137 nonzero entries.
%   b, a 33 x 1 source vector.
%   Ik, a 1 x 6 cell array with 3 interior unknowns per subdomain.
%   Gamma = (19:33)';
% -------------------------


% Default arguments and assertions
arguments
    x (1,1) double {mustBePositive,mustBeInteger} = 2
    y (1,1) double {mustBePositive,mustBeInteger} = 2
    k (1,1) double {mustBePositive,mustBeInteger} = 4
    n (1,1) double {mustBePositive,mustBeInteger} = 16
    sourceFcn (1,1) function_handle = @(x,y) 1
    c (1,1) double {mustBeReal,mustBeFinite} = 0
    m (1,1) double {mustBeNonnegative,mustBeInteger} = 0
    nRows (1,1) double {mustBePositive,mustBeInteger} = 2
end

% Geometric assertion so that the k subdomains form a rectangular domain
% consisting of nRows rows and nCols columns of subdomains.
assert(mod(k, nRows) == 0,'nRows must divide k.');
nCols = k/nRows;

% Determine number of intervals for each dimension of each subdomain.
h = 1/n;                 % Uniform grid spacing
nxLocal = n*x;           % Number of intervals in x-dim for each subdomain
nyLocal = n*y;           % Number of intervals in y-dim for each subdomain

% Ensure that all subdomains contain atleast some unknowns.
assert(nxLocal >= 2 && nyLocal >= 2, ...
       'Mesh resolution is too coarse, increase n.');

% Determine the number of intervals in each dimension of the global
% rectangular domain.
nx = nCols*nxLocal;
ny = nRows*nyLocal;

% Determine the number of interior nodes in each dimension.
% Recall that for k-intervals, there are (k-1)-interior gridpoints/nodes.
Nx = nx-1;
Ny = ny-1;

% Determine the number of unknown nodes in the global domain, the
% interior of each subdomain, and the interface.
N = Nx*Ny;                          % Total number of unknowns
NLocal = (nxLocal-1)*(nyLocal-1);   % Interior unknown nodes in each subdomain
NGamma = N-k*NLocal;                % Interface unknown nodes

% In accordance with Yousef Saad's Sparse Iterative Methods Chapter 14.
% Record the global indices relative to the resulting matrix A.
% The unknowns are ordered so that A has the following structure:
%        [ B1    0   ...   0    E1 ]
%        [  0   B2   ...   0    E2 ]
%    A = [ ...  ...  ...  ...  ... ]
%        [  0    0   ...   Bk   Ek ]
%        [ E1'  E2'  ...   Ek'   C ]
% B1,...,Bk correspond to the interiors of subdomains 1,...,k.
% E1,...,Ek represent the coupling between their respective
% subdomain interiors and the shared interface.
% C corresponds to the interface unknowns.
% The zero blocks arise because distinct subdomain interiors
% do not have any direct finite-difference connections.
% All interaction between them occurs through the interface.
Ik = cell(1,k);
gridInds = zeros(Nx,Ny);

for row = 1:nRows
    for col = 1:nCols
        % Determine the subdomain number and the grid indices of its interior.
        % Here ix corresponds to the horizontal grid indices (x-coordinate),
        % while iy corresponds to the vertical grid indices (y-coordinate).
        q = (row-1)*nCols+col;
        ix = (col-1)*nxLocal+1:col*nxLocal-1;
        iy = (row-1)*nyLocal+1:row*nyLocal-1;

        % Skip the preceding q-1 subdomain interiors when numbering the
        % current subdomain. Store the global indices at their physical
        % grid locations, with the horizontal grid index varying first.
        Ik{q} = ((q-1)*NLocal+1:q*NLocal)';
        gridInds(ix,iy) = reshape(Ik{q},nxLocal-1,nyLocal-1);
    end
end

% Interface unknowns occur at the remaining unnumbered gridpoints,
% including the intersections of horizontal and vertical interfaces.
% k*NLocal skips the interiors of all k subdomains. Number the interface
% unknowns from left to right, then bottom to top, using one horizontal
% grid row at a time to avoid constructing a full-grid mask.
Gamma = (k*NLocal+1:N)';
count = k*NLocal;
for j = 1:Ny
    onGamma = gridInds(:,j) == 0;
    numInterface = nnz(onGamma);
    gridInds(onGamma,j) = (count+1:count+numInterface)';
    count = count+numInterface;
end
assert(count == N && numel(Gamma) == NGamma, ...
       'Unexpected number of interface unknowns.');

% Determine the number of connections between adjacent unknowns.
numHorizontal = (Nx-1)*Ny;    % Horizontal connections
numVertical = Nx*(Ny-1);      % Vertical connections

% According to the 5-point stencil, each unknown contributes one diagonal
% entry (specifically = 4/h^2), while EACH connection contributes two
% symmetric off-diagonal entries (specifically = -1/h^2).
numNNZ = N+2*(numHorizontal+numVertical);

% Allocate space.
% The three vectors (row,col,val) in combination provide a row index, column
% index, and value corresponding to a nonzero entry in A. This is our form
% of triplet storage which we will later use to construct A directly.
% Apply the (uniform) mesh-spacing factor 1/h^2 when assigning the triplets
% to avoid subsequently scaling the entire sparse matrix.
invh2 = 1/h^2;
rows = zeros(numNNZ,1);
cols = zeros(numNNZ,1);
values = -invh2*ones(numNNZ,1); % Assume entries are -1/h^2 unless told otherwise,
                              % due to the high presence of these coefficients
                              % in the 5-point stencil.

% Assign all diagonal entries according to the 5-point stencil
% which guarantees a 4/h^2 in the diagonal position.
% All remaining entries have a coefficient of -1/h^2, again
% in accordance with the 5-point stencil.
rows(1:N) = (1:N)';
cols(1:N) = (1:N)';
values(1:N) = 4*invh2;
count = N; % Number of (row,col,value)'s filled out so far

% Iterate over all interior unknown nodes, one horizontal grid row at a time.
% Here j corresponds to the vertical grid index (y-coordinate), while
% gridInds(:,j) contains the global indices of the unknowns in this row.
% Use symmetry to fill out the remaining entries, recording only the left
% and lower connections and their symmetric counterparts.
% This requires only row-sized temporary index arrays.
for j = 1:Ny
    q = gridInds(:,j);

    % Left/Right Node Symmetry:
    % Only connect adjacent interior unknowns in the current horizontal row.
    % Enforce symmetry, A_{p,q} = A_{q,p}, for every horizontal connection.
    if Nx > 1
        idx = count+(1:Nx-1);
        rows(idx) = q(2:end);
        cols(idx) = q(1:end-1);
        count = count+Nx-1;

        idx = count+(1:Nx-1);
        rows(idx) = q(1:end-1);
        cols(idx) = q(2:end);
        count = count+Nx-1;
    end

    % Upper/Lower Node Symmetry:
    % The lower neighbor is an exterior BC node when j = 1. Otherwise,
    % determine the global indices of the lower neighbors of this row.
    % Enforce symmetry, A_{p,qLower} = A_{qLower,p}.
    if j > 1
        qLower = gridInds(:,j-1);
        idx = count+(1:Nx);
        rows(idx) = q;
        cols(idx) = qLower;
        count = count+Nx;

        idx = count+(1:Nx);
        rows(idx) = qLower;
        cols(idx) = q;
        count = count+Nx;
    end
end
% Verify that the number of recorded triplets is correct for testing
% purposes.
assert(count == numNNZ,'Unexpected number of nonzero entries.');
clear q qLower idx
% Construct the sparse finite-difference matrix.
A = sparse(rows,cols,values,N,N);

% Rid of extra unneeded data.
clear rows cols values

% Evaluate the source function at the geometric coordinates
% corresponding to the current unknowns.
% Evaluate one horizontal grid row at a time to avoid constructing full
% coordinate matrices. Scalar evaluation also supports nonvectorized f.
b = zeros(N,1);
xCoords = (1:Nx)'*h;
for j = 1:Ny
    q = gridInds(:,j);
    b(q) = arrayfun(@(xi) sourceFcn(xi,j*h),xCoords);

    % Incorporate the constant Dirichlet boundary condition u = c
    % into the right-hand side source vector b.
    % Each exterior boundary neighbor contributes c/h^2. Unknowns adjacent
    % to two exterior boundaries receive two contributions. If there is
    % only one interior row or column, both opposite boundaries contribute.
    % Internal interfaces are not exterior Dirichlet boundary nodes.
    if c ~= 0 % Not needed if c = 0, homogeneous BCs
        if j == 1
            b(q) = b(q)+c*invh2;
        end
        if j == Ny
            b(q) = b(q)+c*invh2;
        end
        b(q(1)) = b(q(1))+c*invh2;
        b(q(end)) = b(q(end))+c*invh2;
    end
end
clear q xCoords


%%%% AI Acknowledgement: To determine the overlap, we got help from
%%%% chatGPT, as it was quite non-trivial.
%%%%
% If the corresponding output is requested, construct overlapping subdomains
% Jk{1},...,Jk{k} for subsequent use in the additive and multiplicative
% Schwarz methods.
if nargout > 4
    % Initially, each overlapping subdomain consists of its respective
    % interior unknowns and the interface unknowns along its edges,
    % including interface intersections at its corners.
    % So, for m = 0, adjacent subdomains still share interface unknowns.
    %
    % Extend each subdomain by m additional layers of unknowns per edge.
    % Unlike the graph-distance expansion in Construct_Tshape.m, this extension
    % preserves the rectangular shape of each subdomain and includes the
    % diagonal corners of the extended rectangle.
    %
    % Introducing overlap does not change A or b,
    % nor does it change Ik or Gamma.
    Jk = cell(1,k);
    for row = 1:nRows
        for col = 1:nCols
            q = (row-1)*nCols+col;
            % Determine the horizontal and vertical extent of the extended
            % subdomain. Restrict these indices to the global interior
            % gridpoints, since exterior BC nodes are not unknowns.
            iMin = max(1,(col-1)*nxLocal-m);
            iMax = min(Nx,col*nxLocal+m);
            jMin = max(1,(row-1)*nyLocal-m);
            jMax = min(Ny,row*nyLocal+m);
            % Record the global indices of all unknowns belonging to the
            % current overlapping subdomain, in increasing order.
            Jk{q} = sort(reshape(gridInds(iMin:iMax,jMin:jMax),[],1));
        end
    end
end
%%%% END OF CHATGPT USAGE

end
