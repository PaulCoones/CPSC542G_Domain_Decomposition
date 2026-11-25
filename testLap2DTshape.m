%{
    testLap2DTshape.m tests the outputs of the Lap2DTshape.m function.
    Including the output matrix A, the source vector output b, the
    indicies I1, I2, Gamma, J1 and J2
%}

clear;
clc;

%%%% AI Acknowledgment: Used CHATGPT to Generate this Testing Script
%%%% in its entirety.

fprintf('Testing: %s\n\n',which('Lap2DTshape'));
tol = 1e-12;

%% Test 1: Default parameters and matrix properties
[A,b,I1,I2,Gamma,J1,J2] = Lap2DTshape();
N = 2945; % 63*31 + 31*31 + 31

assert(issparse(A));
assert(isequal(size(A),[N,N]));
assert(isequal(size(b),[N,1]));
assert(all(b == 1));
assert(isequal(I1,(1:1953)'));
assert(isequal(I2,(1954:2914)'));
assert(isequal(Gamma,(2915:2945)'));
assert(isequal(J1,[I1;Gamma]));
assert(isequal(J2,[I2;Gamma]));
assert(isequal([I1;I2;Gamma],(1:N)'));
assert(issymmetric(A));
assert(nnz(A(I1,I2)) == 0);
assert(all(diag(A) == 4*16^2));
assert(nnz(A) == 5*N-2*(63+31+31+1));
[~,flag] = chol(A);
assert(flag == 0,'A is not positive definite.');
fprintf('Test 1 passed: Default parameters and matrix properties.\n');

%% Test 2: Exact example from the function documentation
% A nonconstant source, c = 1, and one additional layer of overlap.
f = @(x,y) x+y;
[A,b,I1,I2,Gamma,J1,J2] = Lap2DTshape(4,2,2,2,1,1,f,1,1);

AExact = [ 4 -1  0  0  0;
          -1  4 -1  0 -1;
           0 -1  4  0  0;
           0  0  0  4 -1;
           0 -1  0 -1  4];
bExact = [5;4;7;8;6];

assert(isequal(full(A),AExact));
assert(isequal(b,bExact));
assert(isequal(I1,[1;2;3]));
assert(isequal(I2,4));
assert(isequal(Gamma,5));
assert(isequal(J1,(1:5)'));
assert(isequal(J2,[2;4;5]));
assert(isequal(intersect(J1,J2),[2;4;5]));
fprintf('Test 2 passed: Exact five-unknown example.\n');

%% Test 3: Independent stencil and overlap checks for multiple geometries
% Columns: x1, y1, x2, y2, a, n.
% Include asymmetric geometries and the smallest permitted subdomains.
cases = [4 2 2 2 0 2;   % Left L-shape
         4 2 2 2 1 3;   % Symmetric T-shape
         4 2 2 2 2 2;   % Right L-shape
         5 2 2 3 1 3;   % Off-center T-shape
         2 1 2 2 0 2;   % Rectangular domain
         2 2 2 2 0 1;   % One unknown in each region
         5 2 2 2 3 1;   % One interior row per subdomain
         1 2 1 1 0 2];  % One interior column in each subdomain

f = @(x,y) x+10*y;
c = -2.5;

for t = 1:size(cases,1)
    x1 = cases(t,1); y1 = cases(t,2);
    x2 = cases(t,3); y2 = cases(t,4);
    a = cases(t,5); n = cases(t,6);

    % Reference coordinates and stencil, constructed independently
    % of the triplet assembly using the Manhattan distance.
    [Ar,br,R1,R2,RG,X,Y] = referenceSystem(x1,y1,x2,y2,a,n,f,c);
    N = size(Ar,1);

    % Independent geometric distance to the shared interface.
    % X,Y are integer grid indices, not physical coordinates.
    % For this geometry, the shortest stencil distance from any
    % node to Gamma equals its minimum Manhattan distance to Gamma.
    distGamma = min(abs(X-X(RG)')+abs(Y-Y(RG)'),[],2);

    % Test both small overlaps and an overlap large enough to saturate.
    for m = [0,1,2,4,max(distGamma)+1]
        [A,b,I1,I2,Gamma,J1,J2] = ...
            Lap2DTshape(x1,y1,x2,y2,a,n,f,c,m);

        assert(issparse(A) && issymmetric(A));
        assert(isequal(size(A),[N,N]));
        assert(isequal(size(b),[N,1]));
        assert(norm(full(A)-Ar,inf) <= tol*norm(Ar,inf), ...
            'Stencil mismatch in geometry %d.',t);
        assert(norm(b-br,inf) <= tol*max(1,norm(br,inf)), ...
            'Source or BC mismatch in geometry %d.',t);
        assert(isequal(I1,R1) && isequal(I2,R2) && isequal(Gamma,RG));
        assert(nnz(A) == nnz(Ar));
        assert(nnz(A(I1,I2)) == 0);

        % Expected overlap sets from geometric distances.
        J1Exact = [R1;R2(distGamma(R2)<=m);RG];
        J2Exact = [R1(distGamma(R1)<=m);R2;RG];
        assert(isequal(J1,J1Exact),'Incorrect J1 in geometry %d, m=%d.',t,m);
        assert(isequal(J2,J2Exact),'Incorrect J2 in geometry %d, m=%d.',t,m);
        assert(isequal(union(J1,J2),(1:N)'));
        assert(isequal(intersect(J1,J2),find(distGamma<=m)));
        assert(numel(J1)+numel(J2) == N+numel(intersect(J1,J2)));
    end

    [~,flag] = chol(A);
    assert(flag == 0);
end
fprintf('Test 3 passed: Independent stencil and overlap checks (%d geometries).\n', ...
    size(cases,1));

%% Test 4: Explicit overlap expansion, monotonicity, and saturation
f = @(x,y) 1;
[A0,b0,I10,I20,G0,J10,J20] = Lap2DTshape(4,2,2,2,1,1,f,0,0);
assert(isequal(J10,[1;2;3;5]) && isequal(J20,[4;5]));
assert(isequal(intersect(J10,J20),G0));

[A1,b1,I11,I21,G1,J11,J21] = Lap2DTshape(4,2,2,2,1,1,f,0,1);
assert(isequal(J11,(1:5)') && isequal(J21,[2;4;5]));
assert(all(ismember(J10,J11)) && all(ismember(J20,J21)));

[A2,b2,I12,I22,G2,J12,J22] = Lap2DTshape(4,2,2,2,1,1,f,0,2);
assert(isequal(J12,(1:5)') && isequal(J22,(1:5)'));
assert(all(ismember(J11,J12)) && all(ismember(J21,J22)));

[A3,b3,~,~,~,J13,J23] = Lap2DTshape(4,2,2,2,1,1,f,0,100);
assert(isequal(J13,J12) && isequal(J23,J22));
assert(isequal(A0,A1,A2,A3) && isequal(b0,b1,b2,b3));
assert(isequal(I10,I11,I12) && isequal(I20,I21,I22) && isequal(G0,G1,G2));
fprintf('Test 4 passed: Overlap monotonicity, saturation, and invariance.\n');

%% Test 5: Constant Dirichlet BCs
f = @(x,y) x-y;
[A0,b0] = Lap2DTshape(4,2,2,3,1,8,f,0);
u0 = A0\b0;
N = size(A0,1);

for c = [-2,1,3.5]
    [A,b] = Lap2DTshape(4,2,2,3,1,8,f,c);
    assert(isequal(A,A0));
    assert(norm(b-b0-c*(A0*ones(N,1)),inf) <= tol*max(1,norm(b,inf)));
    u = A\b;
    assert(norm(u-u0-c,inf) <= 1e-10*max(1,norm(u,inf)));

    % For a zero source, the exact solution is u = c everywhere.
    [Az,bz] = Lap2DTshape(4,2,2,3,1,8,@(x,y) 0,c);
    uz = Az\bz;
    assert(norm(uz-c,inf) <= 1e-10*max(1,abs(c)));
end
fprintf('Test 5 passed: Constant Dirichlet BCs.\n');

%% Test 6: Manufactured analytical solution on a rectangular domain
% u(x,y) = c+x*(Lx-x)*y*(Ly-y).
% -Delta u = 2*(x*(Lx-x)+y*(Ly-y)).
% The 5-point stencil is exact for this polynomial (in exact arithmetic).
Lx = 2; Ly = 3; c = 1.5; n = 5;
f = @(x,y) 2*(x.*(Lx-x)+y.*(Ly-y));
ue = @(x,y) c+x.*(Lx-x).*y.*(Ly-y);
[A,b] = Lap2DTshape(Lx,1,Lx,2,0,n,f,c);
[~,~,~,~,~,X,Y] = referenceSystem(Lx,1,Lx,2,0,n,f,c);
uExact = ue(X/n,Y/n);
u = A\b;
assert(norm(u-uExact,inf) <= 1e-10*max(1,norm(uExact,inf)));
assert(norm(b-A*u,2)/norm(b,2) <= 1e-12);
fprintf('Test 6 passed: Manufactured rectangular solution.\n');

%% Test 7: Manufactured solution on a genuinely T-shaped domain
% For the geometry (4,2,2,2,1), choose u = c+P(x)*Q(y), where
% P = x*(4-x)*(x-1)*(3-x), Q = y*(4-y)*(y-2).
% This satisfies u = c on every exterior boundary segment.
% P'' = 12*x^2-48*x+38, Q'' = 12-6*y.
% Since P is quartic and Q cubic, the discrete residual of the exact
% solution is -2*h^2*Q(y) (A*uExact-b), in exact arithmetic.
P = @(x) x.*(4-x).*(x-1).*(3-x);
Q = @(y) y.*(4-y).*(y-2);
Pdd = @(x) 12*x.^2-48*x+38;
Qdd = @(y) 12-6*y;
c = 0.75;
f = @(x,y) -Pdd(x).*Q(y)-P(x).*Qdd(y);
ue = @(x,y) c+P(x).*Q(y);
nValues = [4,8,16,32];
err = zeros(numel(nValues),1);

for t = 1:numel(nValues)
    n = nValues(t); h = 1/n;
    [A,b,I1,I2,Gamma] = Lap2DTshape(4,2,2,2,1,n,f,c);
    % Independently obtain coordinates without forming a dense N-by-N matrix.
    [X,Y] = referenceCoordinates(4,2,2,2,1,n);
    uExact = ue(X*h,Y*h);
    rExact = A*uExact-b;
    rTheory = -2*h^2*Q(Y*h);
    assert(norm(rExact-rTheory,inf) <= 1e-10*max(1,norm(b,inf)), ...
        'Incorrect manufactured-solution truncation residual.');
    u = A\b;
    err(t) = norm(u-uExact,inf);
    assert(norm(b-A*u,2)/norm(b,2) <= 1e-10);
end
order = log2(err(1:end-1)./err(2:end));
disp(table(nValues',1./nValues',err,[NaN;order], ...
    'VariableNames',{'n','h','MaxError','ObservedOrder'}));
assert(all(diff(err)<0),'Error did not decrease under mesh refinement.');
assert(abs(order(end)-2)<0.25,'Expected approximately second-order convergence.');
fprintf('Test 7 passed: Manufactured T-shaped solution and mesh refinement.\n');

%% Test 8: Omitted arguments and different numbers of outputs
% Check the defaults that depend on preceding geometry arguments.
[A,b,I1,I2,Gamma,J1,J2] = Lap2DTshape(1);
[Ar,br,R1,R2,RG,K1,K2] = Lap2DTshape(1,2,1,2,0,16,@(x,y) 1,0,0);
assert(isequal(A,Ar) && isequal(b,br));
assert(isequal(I1,R1) && isequal(I2,R2) && isequal(Gamma,RG));
assert(isequal(J1,K1) && isequal(J2,K2));
[A,b] = Lap2DTshape(5,2,2,2);
[Ar,br] = Lap2DTshape(5,2,2,2,1,16,@(x,y) 1,0,0);
assert(isequal(A,Ar) && isequal(b,br));

args = {4,2,2,2,1,2,@(x,y) x+y,1,2};
[Ar,br,R1,R2,RG,K1,K2] = Lap2DTshape(args{:});
A = Lap2DTshape(args{:});
assert(isequal(A,Ar));
[A,b,I1,I2,Gamma] = Lap2DTshape(args{:});
assert(isequal(A,Ar) && isequal(b,br));
assert(isequal(I1,R1) && isequal(I2,R2) && isequal(Gamma,RG));
[A,b,I1,I2,Gamma,J1] = Lap2DTshape(args{:});
assert(isequal(J1,K1));
% m omitted versus explicitly set to zero, with all seven outputs.
[A,b,~,~,~,J1,J2] = Lap2DTshape(args{1:8});
[Ar,br,~,~,~,K1,K2] = Lap2DTshape(args{1:8},0);
assert(isequal(A,Ar) && isequal(b,br) && isequal(J1,K1) && isequal(J2,K2));
fprintf('Test 8 passed: Default arguments and output counts.\n');

%% Test 9: Invalid inputs must be rejected
badCalls = {@() Lap2DTshape(0), ...
            @() Lap2DTshape(4,1.5), ...
            @() Lap2DTshape(4,2,-1), ...
            @() Lap2DTshape(4,2,2,0), ...
            @() Lap2DTshape(4,2,2,2,-1), ...
            @() Lap2DTshape(4,2,3,2,2), ...
            @() Lap2DTshape(4,2,2,2,1,0), ...
            @() Lap2DTshape(4,2,2,2,1,1.5), ...
            @() Lap2DTshape(2,1,2,2,0,1), ...
            @() Lap2DTshape(4,2,2,2,1,2,1), ...
            @() Lap2DTshape(4,2,2,2,1,2,@(x,y) 1,Inf), ...
            @() Lap2DTshape(4,2,2,2,1,2,@(x,y) 1,1i), ...
            @() Lap2DTshape(4,2,2,2,1,2,@(x,y) 1,0,-1), ...
            @() Lap2DTshape(4,2,2,2,1,2,@(x,y) 1,0,1.5)};
for t = 1:numel(badCalls)
    rejected = false;
    try
        badCalls{t}();
    catch
        rejected = true;
    end
    assert(rejected,'Invalid input case %d was not rejected.',t);
end
fprintf('Test 9 passed: All %d invalid input cases rejected.\n',numel(badCalls));

fprintf('\nAll 9 test groups passed.\n');

%% Local reference functions
function [X,Y,I1,I2,Gamma] = referenceCoordinates(x1,y1,x2,y2,a,n)
% Construct only the interior coordinates of each rectangular region.
[X1,Y1] = ndgrid(1:n*x1-1,1:n*y1-1);
[X2,Y2] = ndgrid(n*a+1:n*(a+x2)-1,n*y1+1:n*(y1+y2)-1);
XG = (n*a+1:n*(a+x2)-1)';
YG = n*y1*ones(size(XG));
X = [X1(:);X2(:);XG];
Y = [Y1(:);Y2(:);YG];
N1 = numel(X1); N2 = numel(X2);
I1 = (1:N1)';
I2 = (N1+1:N1+N2)';
Gamma = (N1+N2+1:numel(X))';
end

function [A,b,I1,I2,Gamma,X,Y] = referenceSystem(x1,y1,x2,y2,a,n,f,c)
% Independent small-system reference: a pair of distinct unknowns is
% connected iff their Manhattan distance in integer grid indices is 1.
[X,Y,I1,I2,Gamma] = referenceCoordinates(x1,y1,x2,y2,a,n);
N = numel(X);
adjacent = abs(X-X')+abs(Y-Y') == 1;
A = (4*eye(N)-double(adjacent))*n^2;

% Independently count boundary neighbors using geometric membership,
% rather than using the row sums of the coefficient matrix.
d = zeros(N,1);
offsets = [-1 0;1 0;0 -1;0 1];
for k = 1:N
    for r = 1:4
        i = X(k)+offsets(r,1);
        j = Y(k)+offsets(r,2);
        if ~any(X==i & Y==j)
            d(k) = d(k)+1;
        end
    end
end
b = arrayfun(f,X/n,Y/n)+c*n^2*d;
end

%%%% AI Acknowledgment: Used CHATGPT to Generate this Testing Script
%%%% in its entirety.