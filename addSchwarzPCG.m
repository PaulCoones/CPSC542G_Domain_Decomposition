%{
    addSchwarzPCG.m
%}

function [x, flag, relres, iter] = addSchwarzPCG(A, b, Jk, tol, maxIters)
% [x, flag, relres, iter] = addSchwarzPCG(A, b, Jk, tol, maxIters) solves
%   the sparse linear system A*x = b by the Preconditioned Conjugate
%   Gradient (PCG) method, using the additive Schwarz preconditioner. 
%   Given a relative residual tolerance tol and a maximum number of PCG 
%   iterations maxIters, the initial guess is assumed to be zero 
%   (for simplicity). The global unknowns are contained among K possibly 
%   overlapping subdomains: Jk{1},...,Jk{K}.
% Returns:
%   x, the approximate solution of A*x = b, where x(Jk{k}) holds the
%       unknowns belonging to subdomain k
%   flag, the termination flag, as returned by pcg (0 = converged)
%   relres, the relative residual, as reported by pcg
%   iter, the number of PCG iterations, as reported by pcg
% Requires:
%   A is a real sparse symmetric positive definite square N x N matrix
%   b is a real N x 1 vector
%   Jk is a 1 x K cell array with K >= 1
%   The union of Jk{1},...,Jk{K} contains every global index in 1:N at
%       least once
%   tol is a real positive scalar
%   maxIters is a positive integer
% -----
% Example Input:
%   A = sparse([ 2 -1  0;
%               -1  2 -1;
%                0 -1  2]);
%   b = [1; 1; 1];
%   Jk = {[1, 2], [2, 3]};
%   tol = 1e-8;
%   maxIters = 100;
%   [x, flag, relres, iter] = addSchwarzPCG(A, b, Jk, tol, maxIters);
%
% Example Output:
%   x =
%       1.5000
%       2.0000
%       1.5000
%   flag = 0
%   relres = 0
%   iter = 2
% ----------------------

% Initializations
k = numel(Jk); % Calculate the number of subdomains

% Allocate space for the local Cholesky factorizations and their
% corresponding permutations.
% Note: We need cells instead of arrays since elements of the cells do not
% (necessarily) have the same size
cholFactors = cell(1, k);
cholPermutations = cell(1, k);

% In parallel, extract and factorize the local subdomain matrices A_i
parfor i = 1:k

    % Define once to avoid repeated cell extraction.
    localIndices = Jk{i};

    % Extract the matrix restricted to the i-th subdomain (includes
    % overlap)
    A_i = A(localIndices, localIndices);

    % Record the sparse Cholesky factorization, as it is reused.
    % The permutation matrix to reduce fill-in is recorded as a vector
    % for maximal memory efficiency.
    [cholFactors{i}, ~, cholPermutations{i}] = chol(A_i, 'lower', 'vector');

end

% Apply PCG using the additive Schwarz preconditioner. 
% The function handle applies the inverse preconditioner to a given
% global residual without explicitly forming the inverse preconditioner.
% Note: No relaxation parameter omega is applied, since PCG determines
% its steplengths.
[x, flag, relres, iter] = pcg(A, b, tol, maxIters, ...
    @(r) applyAS(r, Jk, cholFactors, cholPermutations), ...
    [], zeros(size(b)));

end


function z = applyAS(r, Jk, cholFactors, cholPermutations)
% z = applyAS(r, Jk, cholFactors, cholPermutations) applies the inverse
%   additive Schwarz preconditioner to the global residual r, by
%   independently solving the local correction systems on K possibly
%   overlapping subdomains: Jk{1},...,Jk{K}, and accumulating their
%   contributions to the global correction z.
%   In accordance to Yousef Saad's Sparse Iterative Methods, Chapter 14,
%   we compute: z = M_AS^{-1} * r = sum_{j=1}^{K} R_j' * A_j^{-1} * R_j * r,
%   where A_j = A(Jk{j}, Jk{j}) is the matrix restricted to the j-th
%   subdomain, R_j restricts a global vector to the j-th subdomain,
%   and R_j' extends a localized vector by zero to the global domainn
% Returns:
%   z, the preconditioned residual M_AS^{-1} * r, where z(Jk{j})
%       contains the accumulated corrections corresponding to the
%       unknowns belonging to subdomain j
% Requires:
%   r is a real N x 1 vector representing the global residual
%   Jk is a 1 x K cell array with K >= 1
%   The union of Jk{1},...,Jk{K} contains every global index in 1:N at
%       least once
%   cholFactors is a 1 x K cell array containing the lower triangular
%       sparse Cholesky factors of the permuted local subdomain matrices
%   cholPermutations is a 1 x K cell array containing the corresponding
%       permutation vectors used in the Cholesky factorization
% -----
% Example Input: Omitted, as it is a helper function
% Example Output: Omitted, as it is a helper function

% Initializations
k = numel(Jk); % Record the number of subdomains

% Allocate space for the independent local corrections
localCorrections = cell(1, k);

% In parallel, compute each local correction independently
parfor j = 1:k

    % Extract the permutation VECTOR from the sparse Cholesky
    % factorization of the current j-th subdomain
    p = cholPermutations{j};

    % Restrict the residual to the subdomain
    % Note: The overlap between subdomains is also part of the
    % subdomain itself
    rLocal = r(Jk{j}); % R_j * r

    % Solve every subdomain, A_j * \delta_j = R_j * r.
    % To do so, perform forwards and backwards substitution using the 
    % provided Cholesky factors (with the permutations, hence rLocal(p) 
    % in the forward substitution)
    y = cholFactors{j}\rLocal(p); % Forwards sub
    x = cholFactors{j}'\y;        % Backwards sub

    % Return to the original ordering by "un-permuting"
    delta = zeros(numel(rLocal), 1);
    delta(p) = x;

    % Record the independent local corrections to later be summed
    localCorrections{j} = delta;
end

% Initialize the accumulated global correction
z = zeros(size(r));

% Accumulate the corrections over all subdomains
for j = 1:k
    % Update the residual using our found corrections
    % Noting that overlapping corrections are summed together
    z(Jk{j}) = z(Jk{j}) + localCorrections{j};
end

% Notice that applyAS.m and addSchwarz.m are almost identical.
% This is because we compute the same value, localCorrections
% in both. Howvever, instead of using it to update the solution
% vector, PCG uses it to compute the its search directions.

end