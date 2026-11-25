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
% Example input: LShapedDomain(2, 1, 1, 2, 1, 0.5)
% Example output: full(A) = [16,-4, 0,-4, 0, 0, 0;
%                            -4,16,-4, 0, 0, 0, 0;
%                             0,-4,16, 0, 0, 0, 0;
%                            -4, 0, 0,16,-4, 0, 0;
%                             0, 0, 0,-4,16,-4, 0;
%                             0, 0, 0, 0,-4,16,-4;
%                             0, 0, 0, 0, 0,-4,16]
%           with interior grid points numbered as:
%              3
%              2
%              1   4   5   6   7
function A = LShapedDomain(n1, m1, n2, m2, h)
    % TODO: first we implement as a full matrix, then sparsify
    
    a = round(n1/h);
    b = round(m1/h);
    c = round(n2/h);
    d = round(m2/h);

    Ny = a;
    Nx = b+d;

    G = zeros(Ny+1, Nx+1);
    AtoG = configureDictionary("double", "cell");
    count = 1;
    for i=2:Ny
        for j=2:Nx
            if ((j < a - 1) || (i > (a - c) + 1))
                G(i, j) = count;
                AtoG{count} = {i, j};
                count = count + 1;
            end
        end
    end

    A = zeros(count - 1, count - 1);

    for k=1:count-1
        [i, j] = AtoG{k};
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