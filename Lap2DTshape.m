%{
    Lap2DTshape.m provides a function for discretizing Poisson's equation 
    subject to a source and under constant Dirichlet boundary conditions (BCs) 
    u = c along all exterior boundaries of the domain.
    The domain of interest is T-shaped, on which we apply (uniform &
    centered) finite differences using a 5-point stencil, producing a
    sparse matrix A and source vector b to be solved elsewhere.
%}

function [A, b, I1, I2, Gamma, J1, J2] = Lap2DTshape(x1, y1, x2, y2, a, ...
                                                     n, sourceFcn, c, m)
% [A, b, I1, I2, Gamma, J1, J2] = Lap2DTshape(x1, y1, x2, y2, a, n, sourceFcn, c, m)
%   Returns the sparse finite-difference matrix A and source vector b
%   corresponding to the discretization of Poisson's equation on a
%   specified T-shaped domain with:
%   Subdomain 1:   [0,x1] x [0,y1], and
%   Subdomain 2: [a,a+x2] x [y1,y1+y2].
%   Subject to constant Dirichlet BCs with value c, and using uniform grid 
%   spacing h=1/n. The degree of overlap between the subdomains is 
%   quantified by m, where m = 0 implies no subdomain extends into the 
%   interior of the other.
% Returns:
%   A, a real symmetric positive definite p x p sparse finite-difference matrix 
%       arising from a 5 point stencil
%   b, a real p x 1 source vector
%   I1, the global indices of the interior unknowns for subdomain 1
%   I2, the global indices of the interior unknowns for subdomain 2
%   Gamma, the global indices of the (shared) interface unknowns
%   J1, the global indices of overlapping unknown for subdomain 1
%   J2, the global indices of overlapping unknowns for subdomain 2
% Requires: x1, y1, x2, y2 are real positive integers
%           a is a real integer satisfying a >= 0 and a + x2 <= x1
%           n is a real positive integer
%           sourceFcn is a function handle taking coordinates (x,y)
%           c is a real scalar representing the exterior boundary value
%           m is a real nonnegative integer
% -----------------------------------
% Example Input:
%   sourceFcn = @(x,y) x+y;
%   [A,b,I1,I2,Gamma,J1,J2] = ...
%       Lap2DTshape(4,2,2,2,1,1,sourceFcn,1,1);
% Note:
%   Subdomain 1: [0,4] x [0,2]
%   Subdomain 2: [1,3] x [2,4]
%   Uniform grid spacing h = 1.
%   Source function f(x,y) = x+y.
%   Exterior Dirichlet BCs u = 1.
%   Degree of overlap m = 1.
%
% Example Output:
%   A (sparse 5x5 matrix) with the full representation:
%       [ 4  -1   0   0   0 ]
%       [-1   4  -1   0  -1 ]
%   A = [ 0  -1   4   0   0 ]
%       [ 0   0   0   4  -1 ]
%       [ 0  -1   0  -1   4 ]
%   b = [5;4;7;8;6]
%   I1 = [1;2;3]
%   I2 = 4
%   Gamma = 5
%   J1 = [1;2;3;4;5]
%   J2 = [2;4;5]


% Default arguments and assertions 
% Converts doubles to integers if necessary
arguments
    x1 (1,1) double {mustBePositive, mustBeInteger} = 4
    y1 (1,1) double {mustBePositive, mustBeInteger} = 2
    x2 (1,1) double {mustBePositive, mustBeInteger} = min(2, x1)
    y2 (1,1) double {mustBePositive, mustBeInteger} = 2
    a  (1,1) double {mustBeNonnegative, mustBeFinite} = floor((x1-x2) / 2)
    n  (1,1) double {mustBePositive, mustBeInteger} = 16
    sourceFcn (1,1) function_handle = @(x,y) 1
    c  (1,1) double {mustBeReal, mustBeFinite} = 0
    m  (1,1) double {mustBeNonnegative, mustBeInteger} = 0
end

% Geometric assertion so that subdomain 1 and 2 are "fully attached"
assert(a+x2 <= x1, ['Subdomain 2 must lie within the x-dimensional ' ...
                    'extent of Subdomain 1.']);
assert(abs(n*a - round(n*a)) < 1e-9, ...
    ['n*a must be a whole number, so ' ...
     'that subdomain 2 starts on a grid line.']);

% Determine number of intervals for each dimension of each subdomain.
h = 1/n;            % Uniform grid spacing        
nx1 = n*x1;         % Number of intervals in x-dim for subdomain 1
ny1 = n*y1;
nx2 = n*x2;
ny2 = n*y2;         % Number of intervals in y-dim for subdomain 2
na = round(n*a);    % Number of intervals until the start of subdomain 2

% Ensure that both subdomains and the interface contain some unknowns.
assert(all([nx1,ny1,nx2,ny2] >= 2), ...
    'Mesh resolution is too coarse, increase n.');

% Determine the number of intervals on the minimal bounding rectangular
% grid which contains and encloses both domains 1 and 2.
% Note that we do not explicitly construct this bounding rectangle.
ny = ny1+ny2;
nx = nx1;

% Determine the number of interior nodes in each dimension.
% Recall that for k-intervals, there are (k-1)-interior gridpoints/nodes.
Nx1 = nx1-1;
Ny1 = ny1-1;
Nx2 = nx2-1;
Ny2 = ny2-1;

% Determine the number of unknown nodes in the interior of each subdomain,
% the interface, and the total number of unknowns.
N1 = Nx1*Ny1;            % Interior unknown nodes in Subdomain 1
N2 = Nx2*Ny2;            % Interior unknown nodes in Subdomain 2
NGamma = Nx2;            % Interface unknown nodes
dimA = N1+N2+NGamma;     % Total number of unknowns

% In accordance to Yousef Saad's Sparse Iterative Methods Chapter 14.
% Record the global indices relative to the resulting matrix A.
% The unknowns are ordered so that A has the following structure:
%        [ B1    0    E1 ]
%    A = [  0   B2    E2 ]
%        [ E1'  E2'    C ]
% B1 and B2 correspond to the interiors of subdomains 1 and 2.
% E1 and E2 represent the coupling between their respective
% subdomain interiors and the shared interface.
% C corresponds to the interface unknowns.
% The zero blocks arise because the two subdomain interiors
% do not have any direct finite-difference connections.
% All interaction between them occurs through the interface.
I1 = (1:N1)';
I2 = (N1+1:N1+N2)';
Gamma = (N1+N2+1:dimA)';

% Determine the number of connections between adjacent unknowns.
numConnections = (Nx1-1)*Ny1 + Nx1*(Ny1-1) ... % Subdomain 1 horiz + vertical connections
               + (Nx2-1)*Ny2 + Nx2*(Ny2-1) ... % Subdomain 2 horiz + vertical connections
               + (NGamma-1) + 2*NGamma;        % Interface   horiz + vertical connections

% According to the 5-point stencil, each unknown contributes one diagonal
% entry (specifically = 4), while EACH connection contributes two symmetric off-diagonal 
% entries (specifically = -1).
numNNZ = dimA+2*numConnections;

% Allocate space.
% The three vectors (row,col,val) in combination provide a row index, column index, 
% and value corresponding to a nonzero entry in A. This is our form of
% compressed matrix storage which we will later use to construct A
% directly.
rows = zeros(numNNZ,1);
cols = zeros(numNNZ,1);
values = -ones(numNNZ,1); % Assume entries are -1 unless told otherwise,
                          % due to the high presence of -1's in the 5-point 
                          % stencil (before scaling by 1/h^2)
b = zeros(dimA,1);

% Assign all diagonal entries according to the 5-point stencil
% which guarantees a 4 in the diagonal position.
% All remaining entries have a coefficient of -1 (before scaling) again 
% in accordance to the 5-point stencil.
rows(1:dimA) = (1:dimA)';
cols(1:dimA) = (1:dimA)';
values(1:dimA) = 4;

count = dimA; % Number of (row,col,value)'s filled out so far

% Iterate over all interior unknown nodes.
% Here i corresponds to the horizontal grid index (x-coordinate),
% while j corresponds to the vertical grid index (y-coordinate).
for j = 1:ny-1
    % Below the interface (< ny1), we include the interior width of
    % subdomain 1 (nx1 = nx). Otherwise, we restrict ourselves to the
    % horizontal extent of subdomain 2.
    if j < ny1
        iInit = 1;
        iFin = nx1-1;
    else
        iInit = na+1;
        iFin = na+nx2-1;
    end

    for i = iInit:iFin
        % Number the unknowns in the order I1, I2, Gamma,
        % producing the downwards block-arrowhead structure
        % needed for the Schur complement. Also determine the global 
        % index of the lower neighbor of the current unknown.
        %
        qLower = 0; % 0 denotes an exterior BC node

        if j < ny1
            % Subdomain 1 interior.
            % Note that in mapping from the 2D grid of indices
            % to 1D, the mult (j-1)*Nx1 skips all preceding horizontal rows,
            % while i determines the position within the current row.
            k = i+(j-1)*Nx1;
            if j > 1
                qLower = k-Nx1; % We must have a lower neighbour if j > 1
            end

        elseif j > ny1
            % Subdomain 2 interior.
            % N1 skips subdomain 1 entirely, while i-na accounts for
            % the horizontal offset a of subdomain 2.
            k = N1+(i-na)+(j-ny1-1)*Nx2;
            if j == ny1+1
                % Lower neighbor belongs to the interface. So skip both
                % subdomains due to the ordering I1, I2, Gamma.
                qLower = N1+N2+(i-na);
            else
                qLower = k-Nx2; % Lower neighbor belongs to subdomain 2.
            end

        else
            % Interface unknowns, occurr exactly when j = ny1.
            % N1+N2 skips the interior unknowns of both subdomains.
            k = N1+N2+(i-na);
            % Lower neighbor belongs to the final interior
            % row of subdomain 1, located at j = ny1-1.
            qLower = i+(ny1-2)*Nx1;
        end


        % Use symmetry to fill out the remaining entries
        % ---
        % Left/Right Node Symmetry:
        if i > iInit % Otherwise left-node is a boundary
            % Enforce symmetry, A_{k,k-1} = A_{k,k-1}
            rows(count+1:count+2) = [k; k-1];
            cols(count+1:count+2) = [k-1; k];
            count = count+2;
        end

        % Upper/Lower Node Symmetry:
        if qLower > 0 % Otherwise lower node is a boundary
            % Enforce symmetry, A_{k,qLOwer} = A_{qLower,k}
            rows(count+1:count+2) = [k; qLower];
            cols(count+1:count+2) = [qLower; k];
            count = count+2;
        end

        % Evaluate the source function at the geometric coordinates
        % corresponding to the current unknown.
        b(k) = sourceFcn(i*h, j*h);

    end
end

% Verify that the number of recorded triplets is correct for testing
% purposes.
assert(count == numNNZ, 'Unexpected number of nonzero entries.');

% Construct the sparse finite-difference matrix.
A = sparse(rows,cols,values,dimA,dimA);

% Rid of extra unneeded data.
clear rows cols values

% Incorporate the constant Dirichlet boundary condition u = c
% into the right-hand size source vector b.
% See appendix for more information on this:
if c ~= 0 % Not needed if c = 0, homogeneous BCs
    b = b+(c/h^2)*sum(A,2);
end

% Apply the (uniform) mesh-spacing factor to all matrix entries.
A = A ./ h^2;

%%%% AI Acknowledgement: To determine the overlap, we got help from
%%%% chatGPT.
%%%%
% If and only if m is specified, construct overlapping subdomains J1 and 
% J2 for subsequent use in the additive and multiplicative Schwar   z methods
if nargout > 5
    % Initially, each overlapping subdomain consists of its
    % respective interior unknowns and the shared interface.
    % So, for m = 0, the intersection of J1 and J2 is
    % precisely Gamma.
    J1 = [I1; Gamma];
    J2 = [I2; Gamma];


    % Extend both subdomains by m additional layers of unknowns.
    %
    % Recall that the sparsity pattern of A describes the connectivity
    % between unknowns in the physical domain.
    %
    % In particular, A(i,j) is nonzero iff i = j or unknowns i
    % and j are adjacent according to the 5-point stencil.
    %
    % Given a set of global indices J, A(:,J) extracts the columns
    % corresponding to all unknowns belonging to J.
    %
    % Applying any(A(:,J),2) identifies all rows containing at
    % least one nonzero entry in these columns.
    %
    % Applying find subsequently returns the global indices of
    % all unknowns adjacent to at least one unknown in J.
    %
    % Since the diagonal entries of A are nonzero, the original
    % unknowns belonging to J are also retained.
    %
    % Consequently, each iteration extends each subdomain by
    % exactly one additional layer of neighboring unknowns,
    % until the entire domain is covered.
    %
    % Note that introducing overlap does not change A or b,
    % nor does it change I1, I2, or Gamma.

    for r = 1:m


        % If both subdomains already contain all unknowns,
        % further extension is unnecessary.
        if numel(J1) == dimA && numel(J2) == dimA
            break;
        end


        % Extend subdomain 1 by one layer, unless it already
        % contains all unknowns of the computational domain.
        if numel(J1) < dimA
            J1 = find(any(A(:,J1),2));
        end


        % Extend subdomain 2 in the same manner.
        if numel(J2) < dimA
            J2 = find(any(A(:,J2),2));
        end


    end


end
%%%% END OF CHATGPT USAGE

end

% % Example Usage: Of I1, I2, J1, J2, and Gamma indices.
% % ---
% % Recall that:
% % The unknowns are ordered so that A has the following structure:
% %        [ B1    0    E1 ]
% %    A = [  0   B2    E2 ]
% %        [ E1'  E2'    C ]
% % B1 and B2 correspond to the interiors of subdomains 1 and 2.
% % E1 and E2 represent the coupling between their respective
% % subdomain interiors and the shared interface.
% % C corresponds to the interface unknowns.
% % The zero blocks arise because the two subdomain interiors
% % do not have any direct finite-difference connections.
% % All interaction between them occurs through the interface.
% % ------------------------------
% % Extract the interior coefficient matrices:
% B1 = A(I1,I1);
% B2 = A(I2,I2);
% 
% % Extract the coupling matrices:
% E1 = A(I1,Gamma);
% E2 = A(I2,Gamma);
% 
% % Extract the interface coefficient matrix:
% C = A(Gamma,Gamma);
% 
% % Extract the corresponding right-hand-side vectors:
% f1 = b(I1);
% f2 = b(I2);
% fGamma = b(Gamma);
%
% % Note that J1 contains I1 and more. So, we can
% % construct the overlapping subdomain coefficient matrices by taking:
% A1 = A(J1,J1);
% A2 = A(J2,J2);
% 
% % Extract the corresponding right-hand-side vectors:
% f1 = b(J1);
% f2 = b(J2);

%%%% AI Acknowledgement: Used ChatGPT to look at the sparsity structure
%%%% below
%%%%

% % Construct coefficient matrices
% [AL,~,I1L,I2L,GammaL] = Lap2DTshape(4,2,2,2,0,4);
% [AT,~,I1T,I2T,GammaT] = Lap2DTshape(4,2,2,2,1,4);
% 
% % Colors
% blue   = [0.22,0.49,0.72];
% green  = [0.22,0.53,0.39];
% purple = [0.56,0.39,0.72];
% grey   = [0.20,0.20,0.20];
% 
% figure('Position',[100,100,1100,550]);
% 
% matrices = {AL,AT};
% I1sets = {I1L,I1T};
% I2sets = {I2L,I2T};
% 
% titles = {'L-shaped Domain','T-shaped Domain'};
% 
% for k = 1:2
% 
%     A = matrices{k};
%     N1 = numel(I1sets{k});
%     N2 = numel(I2sets{k});
%     N = size(A,1);
% 
%     % Determine the indices of all nonzero entries
%     [r,c] = find(A);
% 
%     % Identify nonzero entries belonging to each block
%     maskB1 = (r <= N1) & (c <= N1);
% 
%     maskB2 = (r > N1) & (r <= N1+N2) ...
%         & (c > N1) & (c <= N1+N2);
% 
%     maskGamma = ~(maskB1 | maskB2);
% 
%     subplot(1,2,k);
%     hold on;
% 
%     % Set the internal plot background to grey
%     set(gca,'Color',grey);
% 
%     % Plot the nonzero entries of each block
%     plot(c(maskB1),r(maskB1),'.', ...
%         'Color',blue,'MarkerSize',8);
% 
%     plot(c(maskB2),r(maskB2),'.', ...
%         'Color',green,'MarkerSize',8);
% 
%     plot(c(maskGamma),r(maskGamma),'.', ...
%         'Color',purple,'MarkerSize',8);
% 
%     % Add white block separators
%     xline(N1+0.5,'--w','LineWidth',0.75);
%     yline(N1+0.5,'--w','LineWidth',0.75);
% 
%     xline(N1+N2+0.5,'--w','LineWidth',0.75);
%     yline(N1+N2+0.5,'--w','LineWidth',0.75);
% 
%     % Replicate MATLAB's spy axis orientation
%     set(gca,'YDir','reverse');
% 
%     axis equal;
%     xlim([0.5,N+0.5]);
%     ylim([0.5,N+0.5]);
% 
%     box on;
%     set(gca,'FontSize',11,'LineWidth',0.75);
% 
%     xlabel(sprintf('nz = %d',nnz(A)));
%     title(titles{k},'FontSize',14);
% 
% end
% 
% sgtitle('Finite Difference Sparsity Structures', ...
%     'FontSize',16,'FontWeight','bold');
% 

%%%% END OF CHATGPT USAGE