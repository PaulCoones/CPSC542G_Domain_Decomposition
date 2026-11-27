% [A, b, Ik, Gamma] = Lap2DSquare(sqrt_m, s, sourceFcn, c, n)
%   Returns the sparse finite-difference matrix A and source vector b
%   corresponding to the discretization of Poisson's equation on the
%   square domain [0,L] x [0,L], L = sqrt_m*s, divided into a
%   sqrt_m x sqrt_m grid of m = sqrt_m^2 non-overlapping square
%   subdomains of side s:
%   Subdomain k = (i-1)*sqrt_m + j:  [(i-1)*s, i*s] x [(j-1)*s, j*s],
%   for i, j = 1,...,sqrt_m.
%   Subject to constant Dirichlet BCs with value c, and using uniform grid
%   spacing h=1/n. Unknowns are numbered subdomain by subdomain (each
%   subdomain's interior points column by column), followed by the
%   interface points, so that A has the block structure expected
% Returns:
%   A, a real symmetric positive definite p x p sparse finite-difference
%       matrix arising from a 5 point stencil, where p = (sqrt_m*s*n - 1)^2
%   b, a real p x 1 source vector
%   Ik, a 1 x m cell array, where Ik{k} holds the global indices of the
%       interior unknowns of subdomain k
%   Gamma, the global indices of the interface unknowns, which lie on the
%       lines x = s, 2s, ... and y = s, 2s, ... between subdomains
% Requires: sqrt_m is a real positive integer
%           s is a real positive number such that s*n is an integer >= 2
%           n is a real positive number
%           sourceFcn is a vectorized function handle taking coordinates
%           (x,y), written with elementwise operators (.*, ./, .^)
%           c is a real scalar representing the exterior boundary value
% -----------------------------------
% Example Input:
%   sourceFcn = @(x,y) x+y;
%   [A,b,Ik,Gamma] = Lap2DSquare(2,2,sourceFcn,1,1);
% Note:
%   Domain [0,4] x [0,4], split into m = 4 subdomains of side 2:
%   Subdomain 1: [0,2] x [0,2]     Subdomain 2: [0,2] x [2,4]
%   Subdomain 3: [2,4] x [0,2]     Subdomain 4: [2,4] x [2,4]
%   Uniform grid spacing h = 1, so each subdomain has 1 interior point.
%   Source function f(x,y) = x+y.
%   Exterior Dirichlet BCs u = 1.
%   Interface points: 5 = (1,2), 6 = (2,1), 7 = (2,2), 8 = (2,3),
%   9 = (3,2), where point 7 is shared by all four subdomains.
%
% Example Output:
%   A (sparse 9x9 matrix) with the full representation:
%       [ 4   0   0   0  -1  -1   0   0   0 ]
%       [ 0   4   0   0  -1   0   0  -1   0 ]
%       [ 0   0   4   0   0  -1   0   0  -1 ]
%       [ 0   0   0   4   0   0   0  -1  -1 ]
%   A = [-1  -1   0   0   4   0  -1   0   0 ]
%       [-1   0  -1   0   0   4  -1   0   0 ]
%       [ 0   0   0   0  -1  -1   4  -1  -1 ]
%       [ 0  -1   0  -1   0   0  -1   4   0 ]
%       [ 0   0  -1  -1   0   0  -1   0   4 ]
%   b = [4;6;6;8;4;4;4;6;6]
%   Ik = {1, 2, 3, 4}
%   Gamma = [5;6;7;8;9]
function [A, b, Ik, Gamma] = Lap2DSquare(sqrt_m, s, sourceFcn, c, n)
    h = 1 / n;  % grid spacing
    m = sqrt_m^2; % total number of subdomains
    ns = s*n + 1; % number of grid points along one subdomain side
    N = sqrt_m*(ns-1) + 1; % grid points along one whole side of domain
    q = ns - 2; % interior points along one side of subdomain
    T = q^2; % total number of interior points in subdomain
    Ntot = (N-2)*(N-2); % total number of interior points in domain


    G = zeros(N, N);
    k=0;
    for i=1:sqrt_m
        for j=1:sqrt_m
            offX = (i-1)*(ns-1)+2;
            offY = (j-1)*(ns-1)+2;
  
            G(offY:offY+q-1, offX:offX+q-1) = k*T + reshape(1:T, q, q);
            k = k+1;
        end
    end

    inner = G(2:end-1, 2:end-1);
    onGamma = inner == 0;
    inner(onGamma) = m*T + (1:nnz(onGamma));
    G(2:end-1, 2:end-1) = inner;

    P = G(2:end-1, 2:end-1); % inner values of domain (unshifted)

    % taking 4 views of G, each with a one point shift in a cardinal
    % direction. When constructing the 5-point stencil, the views can
    % be aligned on top of P to extract the correct set of entries for
    % each value.
    nbrs = {G(1:end-2, 2:end-1), G(3:end, 2:end-1), ...
            G(2:end-1, 1:end-2), G(2:end-1, 3:end)};

    % We initialize with only the diagonal elements of A
    I = P(:); % The row index for point k
    J = P(:); % The column index for point k
    V = 4*ones(Ntot, 1); % The value of point k
    nBnd = zeros(size(P));
    % t iterates over the different shifts of G (south, north, west, east) 
    for t=1:4
        % grab the current shift
        Q = nbrs{t};
        % extract all the interior points of the shift (A only stores
        % interior points)
        isU = Q > 0; % is neighbor a interior

        % append to the diagonal elements; the indices of this current
        % shift
        % For the row index, we need to find the center point which is in P
        I = [I; P(isU)];
        % For the column index, we need to find the point which is
        % subtracting which is in Q
        J = [J; Q(isU)];
        % since we're forming a 5-point stencil, outside of the diagonal,
        % all of these shifts would be negative ones (scale by h happens
        % after)
        V = [V; -ones(nnz(isU), 1)];

        % count the number of exterior boundary neighbors, this is required
        % for computing the value of b
        nBnd = nBnd + ~isU;
    end
    A = sparse(I, J, V, Ntot, Ntot) / h^2;

    % We define a grid spanning our domain, and using the x,y indices
    % we calculate the value of b at each point, for points which neighbor
    % an exterior boundary (given by nBnd) we include the c/h^2 term. (if
    % c=0 this term goes to 0 anyways)
    [X, Y] = meshgrid((1:N-2)*h, (1:N-2)*h);
    b = zeros(Ntot, 1);
    b(P(:)) = sourceFcn(X(:), Y(:)) + (c/h^2) * nBnd(:);

    Ik = cell(1, m);
    for k=1:m
        Ik{k} = ((k-1)*T + (1:T))';
    end
    Gamma = (m*T + 1:Ntot)';
end