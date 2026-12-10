%{
    multSchwarz.m 
%}

function [u, i] = multSchwarz(A, b, Jk, tol, maxSweeps, uInit)
% u = multSchwarz(A, b, Jk, tol, maxSweeps, uInit) solves the sparse
%   linear system A*u = b by the multiplicative Schwarz method
%   through propogating residuals. Given a relative residual tolerance tol,
%   a maximum number of FULL Schwarz sweeps maxSweeps, and an initial 
%   guess to the solution uInit. The global unknowns are contained among 
%   K possibly overlapping subdomains: Jk{1},...,Jk{K}.
% Returns:
%   u, the approximate solution of A*u = b, where u(Jk{k}) holds the
%       unknowns belonging to subdomain k
%   i, the number of complete Schwarz iterations performed until convergence
% Requires: 
%   A is a real sparse symmetric positive definite square N x N matrix
%   b is a real N x 1 vector
%   Jk is a 1 x K cell array with K >= 1
%   The union of Jk{1},...,Jk{K} contains every global index in 1:N at
%       least once
%   tol is a real positive scalar
%   maxSweeps is a positive integer 
%   uInit is a real N x 1 vector
% -----
% Example Input:
%   sourceFcn = @(x,y) x+y;
%   [A,b,I1,I2,Gamma,J1,J2] = Construct_Tshape(4,2,2,2,1,1,sourceFcn,1,0);
%   Jk = {J1, J2};
%   tol = 1e-8;
%   maxSweeps = 1000;
%   uInit = zeros(size(b));
%   [u, i] = multSchwarz(A, b, Jk, tol, maxSweeps, uInit)
% Example Output:
%   u = [1.9562, 2.8247, 2.4562, 2.7216, 2.8866]'
%   i = 4
% -----

% Initalizations
k = numel(Jk);   % Record the number of subdomains
uIter = uInit;   % Set current iterate to the initial guess
r = b - A*uIter; % Get the initial global residual

% Calculate the norm of b for the relative stopping criterion
bNorm = norm(b, 2);
if bNorm == 0
    bNorm = 1; % Effectively absolute stopping if ||b|| = 0
end

% Allocate space for the local subdomain matrices, the Cholesky
% factorizations, the permutation matrices, and the residual update
% matrices (called eMatrices)
% Note: We need cells instead of arrays since elements of the cells do not
% (necessarily) have the same size
eMatrices = cell(1, k);
cholFactors = cell(1, k);
cholPermutations = cell(1, k);
boundaryIndices = cell(1, k);

% In parallel, factorize
parfor i = 1:k
    % Define once to avoid repeated memory reads
    localIndices = Jk{i};

    % Determine the adjacent exterior nodes bounding each subdomain
    % connectedNodeIndices = find(any(A(:, localIndices), 2));
    boundaryIndices{i} = setdiff(find(any(A(:, localIndices), 2)), localIndices);

    % Extract the matrix restricted to the i-th subdomain
    A_i = A(localIndices, localIndices);

    % Extract the matrix E, corresponding to the coupling between
    % the local unknowns to the adjacent exterior unknowns outside
    % the subdomain
    % Note: We use this matrix to propagate the residual during a Schwarz 
    % iteration    
    eMatrices{i} = A(boundaryIndices{i}, localIndices);

    % Record the sparse Cholesky factorization, as it is reused.
    % The permutation matrix to reduce fill-in is instead recorded as a
    % vector
    [cholFactors{i}, ~, cholPermutations{i}] = chol(A_i, 'lower', 'vector');
end


% Multiplicative Schwarz Algorithm in Residual Form
for i = 1:maxSweeps

    % Over all k-subdomains
    for j = 1:k

        % Extract the permutation VECTOR from the sparse Cholesky
        % facrotization of the current j-th subdomain
        p = cholPermutations{j};

        % Restrict the residual to the subdomain
        % Note: The overlap between subdomains is also part of the
        % subdomain itself
        rLocal = r(Jk{j});

        % Perform forwards and backwards substitution using the Cholesky
        % factors (with the permutations, hence rLocal(p) in the Forward 
        % sub)
        y = cholFactors{j}\rLocal(p);     % Forwards Sub
        x = cholFactors{j}'\y;            % Backwards Sub

        % Return to the original ordering by "un-permuting"
        delta = zeros(numel(rLocal), 1); % Initialize since we index assign below
        delta(p) = x;

        % Update our current iterate and propagate residual
        uIter(Jk{j}) = uIter(Jk{j}) + delta; 

        % Propagate the residual to the adjacent exterior unknowns
        r(Jk{j}) = 0;
        r(boundaryIndices{j}) = r(boundaryIndices{j}) - eMatrices{j}*delta;
    end

    % Recompute the global residual directly after a fixed number of
    % iterations to account for accumulated FLOP rounding errors.
    % Or when the relative residual meets the requested tolerance.
    if mod(i, 25) == 0 || norm(r, 2) <= tol * bNorm
        r = b - A*uIter;
        if norm(r) <= tol * bNorm
            break;
        end
    end
end

% Final residual calculation and return value
r = b - A*uIter;
if norm(r,2) > tol * bNorm || any(~isfinite(r))
    warning(['Did not converge (or diverged) within maximum number of ' ...
        'provided iterations, maxSweeps = %d.'], maxSweeps);
end
u = uIter;

end