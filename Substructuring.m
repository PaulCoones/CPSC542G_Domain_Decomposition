% u = Substructuring(A, b, Ik, Gamma)
%   Solves the sparse linear system A*u = b by non-overlapping
%   substructuring (the Schur complement method). The unknowns are split
%   into the interiors of K subdomains, Ik{1},...,Ik{K}, and the shared
%   interface Gamma. In parallel, each subdomain block Bk = A(Ik{k},Ik{k})
%   is Cholesky factored (Bk = Lk*Lk') and its contribution to the
%   interface system is formed. The interface system
%       S*uG = gS,  where  S  = C - sum_k Ek'*inv(Bk)*Ek
%                          gS = g - sum_k Ek'*inv(Bk)*fk
%   with C = A(Gamma,Gamma), Ek = A(Ik{k},Gamma), g = b(Gamma) and
%   fk = b(Ik{k}), is then solved (see enableCG). Finally, each subdomain's
%   unknowns are recovered in parallel by back-substitution,
%       uk = inv(Bk)*(fk - Ek*uG),
%   using the Cholesky factors (inv(Bk) is never formed). If enableCG is 
%   true (the default), the interface system is solved
%   by conjugate gradients without forming S: each product S*p costs one
%   forward and one back substitution per subdomain. Otherwise S is
%   formed and the interface system is solved directly.
% Returns:
%   u, the solution of A*u = b, where u(Ik{k}) holds the unknowns of
%   subdomain k and u(Gamma) holds the interface unknowns
%   iters, the number of CG iterations used (0 for the direct solve)
% Requires: A is a sparse symmetric positive definite N x N matrix with
%           no coupling between different subdomain interiors, i.e.
%           A(Ik{i},Ik{j}) = 0 for i ~= j
%           b is a real N x 1 vector
%           Ik is a 1 x K cell array, where Ik{k} holds the global
%           indices of the interior unknowns of subdomain k
%           Gamma is a vector of the global indices of the interface
%           unknowns, such that Ik{1},...,Ik{K} and Gamma together
%           contain each index in 1:N exactly once
%           A parallel pool is optional: without one, the parfor loops
%           run serially
%           enableCG is a logical scalar (default true)
%           tol is a positive real tolerance on the relative residual
%           ||b - A*u|| / ||b|| of the whole system (default 1e-8); pcg's
%           tolerance on the interface system is rescaled to match it
%           maxit is a positive integer, the maximum number of CG
%           iterations (default 1000)
% -----------------------------------
% Example Input:
%   sourceFcn = @(x,y) x+y;
%   [A,b,I1,I2,Gamma] = Construct_Tshape(4,2,2,2,1,1,sourceFcn,1,1);
%   u = Substructuring(A, b, {I1, I2}, Gamma);
%
% Example Output:
%   u = [1.9562; 2.8247; 2.4562; 2.7216; 2.8866]

function [u, iters] = Substructuring(A, b, Ik, Gamma, enableCG, tol, maxit)
arguments
    A
    b
    Ik
    Gamma
    enableCG (1,1) logical = true
    tol (1,1) double = 1e-8
    maxit (1,1) double = 1000
end

    % Easy implementation
    % TODO - generalize for k subdomains
    C = A(Gamma, Gamma);
    g = b(Gamma);

    % Solve the individual systems Ekp, fkp (parallelize)
    K = numel(Ik);

    Bk = cell(1, K);  Ek = cell(1, K);  fk = cell(1, K);

    Lk = cell(1, K);
    %Ekp = cell(1, K);
    fkp = cell(1, K);

    gS = g;

    parfor k=1:K
        B_local = A(Ik{k}, Ik{k});
        E_local = A(Ik{k}, Gamma);
        f_local = b(Ik{k});

        [L, flag, perm] = chol(B_local, 'lower', 'vector'); % LkLk' = Bk

        E_local = E_local(perm, :);
        f_local = L \ f_local(perm);

        Ik{k} = Ik{k}(perm);
        %f = L \ fk{k}(perm);

        gS = gS - E_local'*(L' \ f_local); 

        %Ekp{k} = E;
        Ek{k} = E_local;
        fkp{k} = f_local;
        Lk{k} = L;
    end

    if enableCG && norm(gS) <= tol * norm(b)
        % uG = 0 already meets the tolerance (with one subdomain there are no
        % interface unknowns at all), so pcg has nothing to do
        uG = zeros(size(gS));
        iters = 0;
    elseif (enableCG)
        [CL, flag, perm] = chol(C, 'lower', 'vector');

        Sfun = @(p) applyS(p, C, Ek, Lk);   % S is never formed
        Mfun = @(r) applyCInverse(CL, perm, r);

        % perform "change of units" on tol so it's consistent with other
        % methods.
        tolG = tol * norm(b) / norm(gS);

        [uG, flag, relres, iters] = pcg(Sfun, gS, tolG, maxit, Mfun);

        if flag ~= 0
            warning('Substructuring:noConvergence', 'pcg flag %d after %d iterations (relres %.1e).', flag, iters, relres);
        end
    else
        S = C;
        parfor k = 1:K
            X = Lk{k} \ Ek{k};
            S = S - X' * X;                 % S = C - sum_k Ek'*inv(Bk)*Ek
        end
        uG = full(S) \ gS;
        iters = 0;
    end
    
    % solve for u's of each subdomain (parallelize)
    uk = cell(1, K);
    parfor k=1:K
        L = Lk{k};
        uk{k} = L' \ (fkp{k} - L \ (Ek{k}*uG));
    end

    u = zeros(size(b));
    for k=1:K
        u(Ik{k}) = uk{k};
    end
    u(Gamma) = uG;
end

function Sp = applyS(p, C, Ek, Lk)
    % S*p = C*p - sum_k Ek'*inv(Bk)*Ek*p, with inv(Bk) as two triangular solves
    Sp = C * p;
    parfor k = 1:numel(Lk)
        L = Lk{k};
        % Sp = C*p - sum_k (E_k'*B_k^{-1}E_k*p)
        Sp = Sp - Ek{k}' * (L' \ (L \ (Ek{k} * p)));
    end
end

function z = applyCInverse(CL, perm, r)
    z = zeros(size(r));
    z(perm) = CL' \ (CL \ r(perm)); 
end

function [x, it] = conjGrad(Sfun, g, tol, maxit)
    x = zeros(size(g));
    ng = norm(g);
    if ng == 0
        it = 0; 
        return; 
    end
    r = g;  
    p = r;  
    rr = r'*r;
    for it = 1:maxit
        Sp = Sfun(p); % compute S * p
        alpha = rr / (p' * Sp); % find length along p which minimizes residual
        x = x + alpha * p; % update x (Sx = g)
        r = r - alpha * Sp; % update residual by removing component of p
        rrNew = r' * r;
        if sqrt(rrNew) <= tol * ng
            return; 
        end
        % compute new p that is S-conjugate (p_new.'Sp_old = 0)
        % at each step we're calculating a p orthogonal to all previous p
        % hence after n steps, we would remove all error in the system.
        p = r + (rrNew / rr) * p;
        rr = rrNew;
    end
    warning('Substructuring:noConvergence', ...
        'CG stopped after %d iterations without reaching tol.', maxit);
end

%%% Personal Notes - Ignore

% When discretized into solutions for each domain we get:
% B1*u1 + E1*ug = f1
% B2*u2 + E2*ug = f2
% E1'*u1 + E2'*u2 + C*ug = g

% Re-arranging equation 1 & 2 above to solve for x:
% u1 = B1^(-1)*f1 - B1^(-1)E1*ug
% u2 = B2^(-1)*f2 - B2^(-1)E2*ug

% substituting into equation 3:
% E1'*u1 + E2'*u2 + C*ug = g
% E1'*B1^(-1)*f1 - E1'*B1^(-1)*E1*ug + ...
%   E2'*B2^(-1)*f2 - E2'*B2^(-1)*E2*ug + C*ug = g
% (C - E1'*B1^(-1)*E1 - E2'*B2^(-1)*E2)ug = g - E1'B1^(-1)f1 - ...
%   E2'B2^(-1)f2

% Here S = C - E1'*B1^(-1)*E1 - E2'*B2^(-1)*E2
%      gS = g - E1'*B1^(-1)*f1 - E2'*B2^(-1)*f2

% Using cholesky, we get:
% L1 s.t. L1L1' = B1
% L2 s.t. L2L2' = B2

% Substituting to S:
% S = C - E1'*(L1L1')^(-1)*E1 - E2'*(L2L2')^(-1)*E2
%   = C - E1'*L1'^(-1)L1^(-1)E1 - E2'*L2'^(-1)L2^(-1)E2
%   = C - (L1^(-1)E1)'(L1^(-1)E1) - (L2^(-1)E2)'(L2^(-1)E2)

% Instead of directly computing the inverse we can solve the linear
% systems for L1^(-1)E1 and L2^(-1)E2 (refer below)

% Then consider gS:
% gS = g - E1'*B1^(-1)*f1 - E2'*B2^(-1)*f2
%    = g - E1'*(L1L1')^(-1)*f1 - E2'*(L2L2')^(-1)*f2
%    = g - E1'L1'^(-1)L1^(-1)*f1 - E2'L2'^(-1)L2^(-1)*f2
%    = g - (L1^(-1)E1)'L1^(-1)f1 - (L2^(-1)E2)'L2^(-1)f2

% We already solve L1^(-1)E1, L1^(-1)E2, and we can similarly solve for
% L1^(-1)f1, L2^(-1)f2 using a linear system