clear all; clc;

kappa = 1.0; % material parameter

exact   = @(x,y) sin(x)*sin(y);
exact_x = @(x,y) cos(x)*sin(y);
exact_y = @(x,y) sin(x)*cos(y);
g_data  = @(x,y) exact(x,y);

h = @(x,y) -1.0 * kappa * exact_x(x,y);
f = @(x,y) 2*sin(x)*sin(y);

mesh = read_gmsh_mesh('../../gmsh-files/square.m');

IEN = mesh.tri;
x_coor = mesh.coords(:,1);
y_coor = mesh.coords(:,2);

n_el = size(IEN,1);
n_en = size(IEN,2);
n_np = size(x_coor,1);

dir_nodes = unique(mesh.edge_dirichlet)';
free_nodes = setdiff(1:n_np, dir_nodes);

n_eq = size(free_nodes,1);

% quadrature rule
n_int = 3;
[xi, eta, weight] = Gauss_tri(n_int);

ID = zeros(n_np, 1);
ID(free_nodes) = 1 : n_eq;
LM = ID(IEN);

K = zeros(n_eq, n_eq);
F = zeros(n_eq, 1);

for ee = 1 : n_el
    x_ele = x_coor(IEN(ee,:));
    y_ele = y_coor(IEN(ee,:));

    k_ele = zeros(n_en, n_en);
    f_ele = zeros(n_en, 1);

    for ll = 1 : n_int
    end
end





% EOF