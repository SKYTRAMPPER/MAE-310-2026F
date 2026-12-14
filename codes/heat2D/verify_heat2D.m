function [h,err_L2,err_H1] = verify_heat2D(show_plot)
% Verify the P1 heat solver using a manufactured solution.
% Structured meshes isolate the FEM convergence study from the mesh reader.
% The same driver is used for these meshes and the default Gmsh mesh.

if nargin < 1
    show_plot = true;
end

% Verify the error evaluator before using it to assess the solver.
test_compute_error();

n = [8 16 32];
h = sqrt(2)./n;
err_L2 = zeros(size(n));
err_H1 = zeros(size(n));

fprintf('\nCode verification: P1 heat equation\n');
fprintf('%8s %12s %12s %9s %12s %9s\n', ...
    'n','h','L2 error','rate','H1 error','rate');

for ii = 1 : length(n)
    mesh = square_mesh(n(ii));
    [err_L2(ii),err_H1(ii)] = driver(mesh,false);

    if ii == 1
        r_L2 = NaN;
        r_H1 = NaN;
    else
        r_L2 = log(err_L2(ii-1)/err_L2(ii)) / log(h(ii-1)/h(ii));
        r_H1 = log(err_H1(ii-1)/err_H1(ii)) / log(h(ii-1)/h(ii));
    end
    fprintf('%8d %12.4e %12.4e %9.3f %12.4e %9.3f\n', ...
        n(ii),h(ii),err_L2(ii),r_L2,err_H1(ii),r_H1);
end

% P1 asymptotic rates on shape-regular meshes for this smooth solution.
assert(all(isfinite([err_L2 err_H1])) && ...
    all(err_L2 > 0) && all(err_H1 > 0), 'Invalid error norm.');
assert(all(diff(err_L2) < 0) && all(diff(err_H1) < 0), ...
    'The errors should decrease under mesh refinement.');
assert(abs(r_L2-2.0) < 0.2, 'L2 convergence rate is not close to 2.');
assert(abs(r_H1-1.0) < 0.1, 'H1 convergence rate is not close to 1.');
fprintf('PASS: expected FEM convergence rates.\n');

if show_plot
    figure;
    loglog(h,err_L2,'o-',h,err_H1,'s-', ...
        h,err_L2(1)*(h/h(1)).^2,'--', ...
        h,err_H1(1)*(h/h(1)),'--');
    xlabel('h (maximum element diameter)');
    ylabel('Absolute error norm');
    legend('L2 error','H1 error','O(h^2)','O(h)','Location','best');
    title('Code verification: 2D heat equation');
    grid on;
end
end

function mesh = square_mesh(n)
% Unit square, n-by-n cells, two CCW triangles per cell.
% Same boundary assignment as gmsh-files/square.geo:
% Dirichlet on bottom, right and top; Neumann on left.
[x,y] = ndgrid(linspace(0,1,n+1));
mesh.coords = [x(:),y(:)];
id = reshape(1:(n+1)^2,n+1,n+1);

bl = id(1:n,1:n);
br = id(2:n+1,1:n);
tl = id(1:n,2:n+1);
tr = id(2:n+1,2:n+1);

mesh.tri = [bl(:),br(:),tr(:); bl(:),tr(:),tl(:)];

bottom = id(:,1);
right = id(end,:).';
top = id(:,end);
left = id(1,:).';

mesh.edge_dirichlet = [bottom(1:end-1),bottom(2:end); ...
    right(1:end-1),right(2:end); top(1:end-1),top(2:end)];
mesh.edge_neumann = [left(1:end-1),left(2:end)];
mesh.quad = [];
end
