clear all; clc;

exact   = @(x,y) x+y;
exact_x = @(x,y) 1+y;
exact_y = @(x,y) 0;

mesh = read_gmsh_mesh('../../gmsh-files/square_50.m');

IEN = mesh.tri;
x_coor = mesh.coords(:,1);
y_coor = mesh.coords(:,2);

n_np = size(x_coor,1);
uh = zeros(n_np, 1);

for ii = 1 : n_np
  uh(ii) = x_coor(ii) + y_coor(ii);
end

[err_L2, err_H1, err_H1_semi] = compute_error( ...
    IEN, x_coor, y_coor, uh, exact, exact_x, exact_y);

fprintf('L2 error          = %.8e\n', err_L2);
fprintf('H1 error          = %.8e\n', err_H1);
fprintf('H1 seminorm error = %.8e\n', err_H1_semi);

% EOF