%{
    multSchwarz.m 
%}

function u = multSchwarz[A, b Jk, Gamma]
%   u= multSchwarz[A, b, Jk, Gamma] Solves the sparse linear system A*u = b 
%   by the multiplicative Schwarz method. The unknowns are split
%   into K subdomains which are overlapping, Jk[1],...,Jk[K], 
%   and the shared interfaces Gamma[1],...,Gamma[k].
% Returns:
%   u, the solution of A*u = b, where u(Jk[k]) holds the unknowns of
%   subdomain k and u(Gamma[k]) holds the interface unknowns
% Requires: A is a sparse symmetric positive definite square N x N matrix
%           b is real N x 1 vector
%           Ik is a 1 x K cell array, where Ik{k} holds the global
%           indices of the interior unknowns of subdomain k
%           Gamma is a vector of the global indices of the interface
%           unknowns, such that Ik{1},...,Ik{K} and Gamma together
%           contain each index in 1:N exactly once
% -----
% Example Input:
% Example Output:

end