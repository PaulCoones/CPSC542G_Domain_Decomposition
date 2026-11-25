% A = LShapedDomain(n1, m1, n2, m2, h) Returns the 5-point
% stencil finite difference discretization (scaled by 1/h^2) of the
% Laplacian on an L shaped domain made of two rectangular subdomains:
%
%            m1
%          |----|  m2
%        n1|    |------|
%          |    |      | n2
%          |----|------|
%
% Dirichlet boundary conditions are assumed on the outer boundary, so A
% only contains the interior grid points. These are numbered column-wise
% (bottom to top, left to right).
% Requires: n1, m1, n2, m2 are positive numbers that are integer
%           multiples of h, with n2 < n1
%           h is a finite positive number (the grid spacing)
% Time Complexity: ??? TODO ???
% (TODO: the ordering may change after implementation)
% Example input: LShapedDomain(2, 1, 1, 2, 0.5)
% Example output: full(A) = [16	-4	0	0	0	0	-4
%                           -4	16	-4	0	0	0	0
%                           0	-4	16	0	0	0	0
%                           0	0	0	16	-4	0	0
%                           0	0	0	-4	16	-4	0
%                           0	0	0	0	-4	16	-4
%                           -4	0	0	0	0	-4	16]
%           with interior grid points numbered as:
%              1
%              2
%              3   4   5   6   7
function A = LShapedDomain(n1, m1, n2, m2, overlap_degree, h)
    % TODO: first we implement as a full matrix, then sparsify
    
    a = round(n1/h);
    b = round(m1/h);
    c = round(n2/h);
    d = round(m2/h);

    Ny = a;
    Nx = b+d;

    G = zeros(Ny+1, Nx+1);
    count = 1;
    for i=2:Ny
        for j=2:Nx
            if ((j < a - 1) || (i > (a - c) + 1))
                G(i, j) = count;
                count = count + 1;
            end
        end
    end
    

    idx1 = nonzeros(G(:, 1:b));
    idx2 = nonzeros(G(:, b+2:end));

    o = round(overlap_degree*h / 2);
    idxC = nonzeros(G(a-c:end, b+1-o:b+1+o));

    idx1 = setdiff(idx1, idxC);
    idx2 = setdiff(idx2, idxC);

    p = [idx1; idx2; idxC];
    newnum = zeros(count-1, 1, 'int32');
    newnum(p) = 1:count-1;
    G(G > 0) = newnum(G(G > 0));

    A = zeros(count - 1, count - 1);
    AtoG = zeros(count - 1, 2);
    G
    for i=2:Ny
        for j=2:Nx
            if (G(i, j) > 0)
                AtoG(G(i, j), 1) = i;
                AtoG(G(i, j), 2) = j;
            end
        end
    end

    for k=1:count-1
        i = AtoG(k, 1);
        j = AtoG(k, 2);
        A(k, k) = 4 / h^2;
        down = G(i + 1, j);
        up = G(i - 1, j);
        right = G(i, j+1);
        left = G(i, j-1);

        diff = -1 / h^2;
        if (down > 0)
            A(k, down) = diff;
        end
        if (up > 0)
            A(k, up) = diff;
        end
        if (left > 0)
            A(k, left) = diff;
        end
        if (right > 0)
            A(k, right) = diff;
        end
    end

    % For Schur complement we need A to have the structure:
    %
    % [B1    E1
    %     B2 E2
    %  F1 F2  C]
    %

end