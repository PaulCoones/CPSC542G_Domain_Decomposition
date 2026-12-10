%{
    addSchwarz.m
%}

function [u, i] = addSchwarz(A, b, Jk, tol, maxSweeps, uInit, omega)
% [u, i] = addSchwarz(A, b, Jk, tol, maxSweeps, uInit, omega) solves the sparse
%   linear system A*u = b by the additive Schwarz method through propagating
%   residuals. Given a relative residual tolerance tol, a maximum number
%   of FULL Schwarz sweeps maxSweeps, an initial guess to the solution
%   uInit, and a relaxation parameter omega.
%   The global unknowns are contained among K possibly overlapping
%   subdomains: Jk{1},...,Jk{K}.
% Returns:
%   u, the approximate solution of A*u = b, where u(Jk{k}) holds the
%       unknowns belonging to subdomain k
%   i, the number of complete Schwarz iterations performed
% Requires:
%   A is a real sparse symmetric positive definite square N x N matrix
%   b is a real N x 1 vector
%   Jk is a 1 x K cell array with K >= 1
%   The union of Jk{1},...,Jk{K} contains every global index in 1:N at
%       least once
%   tol is a real positive scalar
%   maxSweeps is a positive integer
%   uInit is a real N x 1 vector
%   omega is a real positive scalar 
% -----
% Example Input:
%   sourceFcn = @(x,y) x+y;
%   [A,b,I1,I2,Gamma,J1,J2] = Construct_Tshape(4,2,2,2,1,1,sourceFcn,1,0);
%   Jk = {J1, J2};
%   tol = 1e-8;
%   maxSweeps = 1000;
%   uInit = zeros(size(b));
%   omega = 0.5;
%   [u, i] = addSchwarz(A, b, Jk, tol, maxSweeps, uInit, omega)
% Example Output:
%   u = [1.9562, 2.8247, 2.4562, 2.7216, 2.8866]'
%   i = 30
% -----

% Initalizations
k = numel(Jk);   % Record the number of subdomains
uIter = uInit;   % Set current iterate to the initial guess
r = b - A*uIter; % Get the initial global residual

% Calculate the norm of b for the relative stopping criterion
bNorm = norm(b, 2);
if bNorm == 0
    bNorm = 1; % Works as an absolute stopping criterion if ||b||_2 = 0
end

% Allocate space for the local subdomain matrices, the Cholesky
% factorizations, the permutation matrices, the residual update
% matrices (called eMatrices), and the local and exterior corrections
% to the residuals at each subdomain iteration.
% Note: We need cells instead of arrays since elements of the cells do not
% (necessarily) have the same size
eMatrices = cell(1, k);
cholFactors = cell(1, k);
cholPermutations = cell(1, k);
boundaryIndices = cell(1, k);
localCorrections = cell(1, k);
exteriorCorrections = cell(1, k);

% Allocate space for the number of subdomains containing each global
% unknown var
% Note: These values are important for calculating the change in residual
% after every iteration on k subdomains
occupancy = zeros(size(b));
for i = 1:k
    occupancy(Jk{i}) = occupancy(Jk{i}) + 1;
end

% In parallel, factorize A into local subdomain matrices A_i and more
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
    % The permutation matrix to reduce fill-in is recorded as a vector
    % for maximal memory efficiency.
    [cholFactors{i}, ~, cholPermutations{i}] = chol(A_i, 'lower', 'vector');
end

% Additive Schwarz Algorithm in Residual Form
for i = 1:maxSweeps

    % In parallel, compute each local correction independently
    parfor j = 1:k
    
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
        y = cholFactors{j}\rLocal(p); % Forwards sub
        x = cholFactors{j}'\y;        % Baackwards sub
    
        % Return to the original ordering by "un-permuting"
        delta = zeros(numel(rLocal), 1);
        delta(p) = x;
    
        % Record the independent local corrections to later be summed
        localCorrections{j} = delta;
        exteriorCorrections{j} = eMatrices{j} * delta;
    
    end
    
    % Initialize the accumulated global corrections
    deltaU = zeros(size(uIter));

    % Record residual change within each subdomain
    % Which accounts for all local contributions before looking at
    % coupling with the bounding exterior
    deltaR = -occupancy .* r; 
    
    % Accumulate the corrections over all subdomains
    for j = 1:k
    
        % Account for the local correction in the solution
        deltaU(Jk{j}) = deltaU(Jk{j}) + localCorrections{j};
    
        % Account for the bounding exterior coupling residual changes
        deltaR(boundaryIndices{j}) = deltaR(boundaryIndices{j}) - ...
                                        exteriorCorrections{j};
    end
    
    % Update the global solution and residual
    uIter = uIter + omega*deltaU;
    r = r + omega*deltaR;

    % Recompute the global residual directly after a fixed number of
    % iterations to account for accumulated FLOP rounding errors.
    % Or when the relative residual meets the requested tolerance 
    % for the same reasons.
    if mod(i, 25) == 0 || norm(r, 2) <= tol * bNorm
        r = b - A*uIter;
        if norm(r) <= tol * bNorm
            break;
        end
    end

    % Check for divergence due to possibly non-convergent relaxation parameter
    % inputs, omega
    if ~all(isfinite(r))
        warning(['Divergent residual at iteration %d., terminating the current' ...
                 'additive Schwarz run.'], i);
        break;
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