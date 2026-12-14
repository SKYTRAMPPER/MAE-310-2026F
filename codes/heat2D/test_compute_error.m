function test_compute_error()
% Unit tests for the error evaluator, independent of the FEM solver.
% All reference values below are obtained by analytical integration.

tol = 1.0e-12;
zero = @(x,y) 0.0;

% Unit square, two counterclockwise triangles.
x = [0; 1; 1; 0];
y = [0; 0; 1; 1];
IEN = [1 2 3; 1 3 4];

% Test 1: constant error e = 2 on a domain of area 1.
% L2 = 2, H1 = 2, H1 seminorm = 0.
[L2,H1,H1_semi] = compute_error(IEN,x,y,ones(4,1), ...
    @(x,y) 3.0,zero,zero);
check_error('Constant error',[L2 H1 H1_semi],[2 2 0],tol);

% Skew triangle of area 5/2; a nontrivial geometry mapping.
x_tri = [0; 2; 1];
y_tri = [0; 1; 3];
IEN_tri = [1 2 3];
exact = @(x,y) 3*x-y+2;
exact_x = @(x,y) 3.0;
exact_y = @(x,y) -1.0;

% Test 2: exact reproduction of an affine field.
uh = exact(x_tri,y_tri);
[L2,H1,H1_semi] = compute_error(IEN_tri,x_tri,y_tri,uh, ...
    exact,exact_x,exact_y);
check_error('Exact affine field',[L2 H1 H1_semi],[0 0 0],tol);

% Test 3: e = x+2*y on the skew triangle.
% Integral(e^2) = 155/4; integral(|grad e|^2) = 25/2.
uh = 2*x_tri-3*y_tri+2;
[L2,H1,H1_semi] = compute_error(IEN_tri,x_tri,y_tri,uh, ...
    exact,exact_x,exact_y);
check_error('Nonzero affine error',[L2 H1 H1_semi], ...
    [sqrt(155/4) sqrt(205/4) sqrt(25/2)],tol);

% Test 4: exact = x^2, uh = x on the unit square.
% The nodal errors vanish but the field errors do not.
% Integral((x^2-x)^2) = 1/30; integral((2*x-1)^2) = 1/3.
[L2,H1,H1_semi] = compute_error(IEN,x,y,x, ...
    @(x,y) x^2,@(x,y) 2*x,zero);
check_error('Quadratic interpolation error',[L2 H1 H1_semi], ...
    [sqrt(1/30) sqrt(11/30) sqrt(1/3)],tol);

fprintf('All error evaluator tests passed.\n');
end

function check_error(name,actual,expected,tol)
assert(all(isfinite(actual)) && all(abs(actual-expected) <= tol), ...
    '%s: expected [%g %g %g], obtained [%g %g %g].', ...
    name,expected(1),expected(2),expected(3), ...
    actual(1),actual(2),actual(3));
fprintf('PASS: %s\n',name);
end
