% A = LShapedDomain(n1, m1, n2, m2, overlap_degree, h) Returns the 5-point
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
% (bottom to top, left to right). The overlap_degree defines the amount of
% overlap across the interior boundary between the two subdomains
% (overlap_width = overlap_degree*h).
% Requires: n1, m1, n2, m2 are positive numbers that are integer
%           multiples of h, with n2 < n1
%           overlap_degree is a non-negative integer such that
%           overlap_width is smaller than both m1 and m2
%           h is a finite positive number (the grid spacing)
% Unknowns are ordered [domain 1; domain 2; interface band C], each block
% numbered column-wise (bottom to top, left to right).
% Time Complexity: O(N) time and memory, where N is the number of interior
%           points, N = (n1/h - 1)(m1/h - 1) + (n2/h - 1)(m2/h)
% Example input: [A, N1, N2, NC] = LShapedDomain(2, 1, 1, 2, 1, 0.5)
% Example output: N1 = 3, N2 = 3, NC = 1,
%           full(A) = [16 -4  0  0  0  0 -4
%                      -4 16 -4  0  0  0  0
%                       0 -4 16  0  0  0  0
%                       0  0  0 16 -4  0 -4
%                       0  0  0 -4 16 -4  0
%                       0  0  0  0 -4 16  0
%                      -4  0  0 -4  0  0 16]
%           with interior grid points numbered as:
%              3
%              2
%              1   7   4   5   6
function A = LShapedDomain(n1, m1, n2, m2, overlap_degree, h)
    % TODO: first we implement as a full matrix, then sparsify
    
    a = round(n1/h);
    b = round(m1/h);
    c = round(n2/h);
    d = round(m2/h);
    o = round(overlap_degree*h / 2);

    Ny = a;
    Nx = b+d;

    mask = false(Ny+1, Nx+1);
    mask(2:a, 2:b) = true;
    mask(2:c, 2:b+d) = true

    N = (a-1)*(b-1) + (c-1)*(d);

    inC = false(size(mask));
    inC(2:c, b+1-o:b+1+o) = true;
    inC = inC & mask;

    in1 = false(size(mask));
    in1(2:a, 2:b) = true;
    in1 = in1 & ~inC;

    in2 = mask & ~in1 & ~inC;

    G = zeros(size(mask), 'int32');
    N1 = nnz(in1);
    N2 = nnz(in2);
    NC = nnz(inC);
    G(in1) = 1:N1;
    G(in2) = N1 + (1:N2);
    G(inC) = N1+N2 + (1:NC);

    A = zeros(N, N);
    AtoG = zeros(N, 2);
    for i=2:Ny
        for j=2:Nx
            if (mask(i, j) > 0)
                AtoG(mask(i, j), 1) = i;
                AtoG(mask(i, j), 2) = j;
            end
        end
    end

    for i=2:Ny
        for j=2:Nx
            k = G(i, j);
            if (k == 0)
                continue;
            end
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
    end
end