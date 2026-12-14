% DRIVER_AMR  Adaptive P1 FEM for -div(kappa*grad(u)) = f in 2D.
% Run this script from this folder. No PDE Toolbox or Gmsh is required.
clear; clc; close all;

% ---------------- Problem data (same exact solution as your driver) -----
data.kappa = 1.0;                       % positive SCALAR constant
data.exact   = @(x,y) sin(5*x).*cos(y);
data.exact_x = @(x,y) 5*cos(5*x).*cos(y);
data.exact_y = @(x,y) -sin(5*x).*sin(y);
data.f = @(x,y) 26*data.kappa*sin(5*x).*cos(y);
data.g = data.exact;
% Sign convention: h = kappa*grad(u).n (NOT outward heat flux -kappa*grad(u).n).
% nx,ny are the outward normal of the actual straight mesh boundary edge.
data.h = @(x,y,nx,ny) data.kappa * ...
    (data.exact_x(x,y).*nx + data.exact_y(x,y).*ny);

% ---------------- Initial mesh ------------------------------------------
% Leave empty for the built-in polygonal disk demo.
% To use your original mesh: mesh_file = '../../gmsh-files/circle_8.m';
mesh_file = '';
if isempty(mesh_file)
    mesh = make_demo_mesh(16);   % left boundary: Dirichlet; right: Neumann
else
    mesh = read_gmsh_mesh(mesh_file, 1, 2, 3);
end
mesh = prepare_mesh(mesh);      % orient, remove unused nodes, label NVB edges

% ---------------- Adaptive loop controls --------------------------------
opts.theta = 0.5;               % bulk fraction of SUM of SQUARED indicators
opts.max_steps = 16;            % maximum number of SOLVED meshes
opts.max_elements = 30000;      % hard cap; reject a refinement exceeding it
opts.tol_est = 0;               % absolute estimator tolerance; 0 disables
opts.relative_tol = 0.08;       % eta / eta_initial; 0 disables
opts.n_quad = 19;               % positive triangle quadrature (3,6,19,37)
opts.n_edge_quad = 3;
opts.verbose = true;

[mesh, u, history, eta2, info] = adaptive_poisson(mesh, data, opts);
% Compatibility aliases for inspecting the result as in the old script.
IEN = mesh.tri;
x_coor = mesh.coords(:,1); y_coor = mesh.coords(:,2);
ID = info.ID; LM = info.LM;
L2_error = history.L2(end); H1_error = history.H1semi(end);
plot_amr_result(mesh, u, eta2, history);
% H1_error above is the H1 SEMINORM error, as in the original driver.
% Optional: save('amr_result.mat','mesh','u','history','eta2','data','opts');
