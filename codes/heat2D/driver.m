clear all; clc;

% Timing excludes workspace clearing, printed output, and visualization.
t_total = tic;

kappa = 1.0; % material parameter

exact   = @(x,y) sin(4*pi*x)*cos(2*y);
exact_x = @(x,y) 4*pi*cos(4*pi*x)*cos(2*y);
exact_y = @(x,y) -2*sin(4*pi*x)*sin(2*y);

g_data  = @(x,y) exact(x,y);
h_data = @(x,y) -exact_x(x,y);
f = @(x,y) (16*pi*pi+4)*sin(4*pi*x)*cos(2*y);

h_data = @(x,y) -1.0 * kappa * exact_x(x,y);
f = @(x,y) 2*sin(x)*sin(y);

mesh = read_gmsh_mesh('../../gmsh-files/square_50.m');
=======
t_phase = tic;
mesh = read_gmsh_mesh('../../gmsh-files/square_100.m');
>>>>>>> 09e7fb69fa4ccdd7e1d0f51cfafd009f761918cc

IEN = mesh.tri;
x_coor = mesh.coords(:,1);
y_coor = mesh.coords(:,2);

n_el = size(IEN,1);
n_en = size(IEN,2);
n_np = size(x_coor,1);

dir_nodes = unique(mesh.edge_dirichlet)';
free_nodes = setdiff(1:n_np, dir_nodes);

n_eq = length(free_nodes);
timing.mesh = toc(t_phase);

t_phase = tic;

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
        x_l = 0.0; y_l = 0.0;
        dx_dxi = 0.0; dx_deta = 0.0;
        dy_dxi = 0.0; dy_deta = 0.0;

        for aa = 1 : n_en
            x_l = x_l + x_ele(aa) * Tri(aa, xi(ll), eta(ll));
            y_l = y_l + y_ele(aa) * Tri(aa, xi(ll), eta(ll));
            [Na_xi, Na_eta] = Tri_grad(aa, xi(ll), eta(ll));
            dx_dxi  = dx_dxi  + x_ele(aa) * Na_xi;
            dx_deta = dx_deta + x_ele(aa) * Na_eta;
            dy_dxi  = dy_dxi  + y_ele(aa) * Na_xi;
            dy_deta = dy_deta + y_ele(aa) * Na_eta;
        end

        detJ = dx_dxi * dy_deta - dx_deta * dy_dxi; % Jacobian

        if detJ <= 0
            error('wrong Jacobian at element %d, qp %d', ee, ll);
        end

        for aa = 1 : n_en
            Na = Tri(aa, xi(ll), eta(ll));
            [Na_xi, Na_eta] = Tri_grad(aa, xi(ll), eta(ll));
            Na_x = (Na_xi * dy_deta - Na_eta * dy_dxi) / detJ;
            Na_y = (-Na_xi * dx_deta + Na_eta * dx_dxi) / detJ;
            f_ele(aa) = f_ele(aa) + weight(ll) * Na * f(x_l, y_l) * detJ;
            for bb = 1 : n_en
                [Nb_xi, Nb_eta] = Tri_grad(bb, xi(ll), eta(ll));
                Nb_x = (Nb_xi * dy_deta - Nb_eta * dy_dxi) / detJ;
                Nb_y = (-Nb_xi * dx_deta + Nb_eta * dx_dxi) / detJ;
                k_ele(aa, bb) = k_ele(aa, bb) + weight(ll) * detJ ...
                    * kappa * (Na_x * Nb_x + Na_y * Nb_y); 
            end
        end
    end

    for aa = 1 : n_en
        PP = LM(ee, aa);
        if PP > 0
            F(PP) = F(PP) + f_ele(aa);
            for bb = 1 : n_en
                QQ = LM(ee, bb);
                if QQ > 0
                    K(PP, QQ) = K(PP, QQ) + k_ele(aa, bb);
                else
                    nodeQ = IEN(ee, bb);
                    F(PP) = F(PP) - k_ele(aa, bb) * ...
                        g_data(x_coor(nodeQ), y_coor(nodeQ));
                end
            end
        end
    end

end

timing.volume_assembly = toc(t_phase);

t_phase = tic;
IEN_h = mesh.edge_neumann;
n_el_h = size(IEN_h, 1);
n_en_h = size(IEN_h, 2);
n_int_h = 3;
[ss, ww] = Gauss_1D(n_int_h, -1, 1);

for ee = 1 : n_el_h
    x_ele = x_coor(IEN_h(ee,:));
    y_ele = y_coor(IEN_h(ee,:));

    for ll = 1 : n_int_h
        x_l = 0.0; y_l = 0.0;
        dx_ds = 0.0; dy_ds = 0.0;
        for aa = 1 : n_en_h
            x_l = x_l + x_ele(aa) * PolyShape(1, aa, ss(ll), 0);
            y_l = y_l + y_ele(aa) * PolyShape(1, aa, ss(ll), 0);
            dx_ds = dx_ds + x_ele(aa) * PolyShape(1, aa, ss(ll), 1);
            dy_ds = dy_ds + y_ele(aa) * PolyShape(1, aa, ss(ll), 1);
        end

        detJ = sqrt(dx_ds * dx_ds + dy_ds * dy_ds);

        for aa = 1 : n_en_h
            PP = ID(IEN_h(ee,aa));
            if PP > 0
                F(PP) = F(PP) + ww(ll) * detJ *...
                    PolyShape(1, aa, ss(ll), 0) * h_data(x_l, y_l);
            end
        end   
    end
end

timing.boundary_assembly = toc(t_phase);

t_phase = tic;
sol = K \ F;
timing.solve = toc(t_phase);

t_phase = tic;

disp = zeros(n_np,1);
for ii = 1 : n_np
    index = ID(ii);
    if index > 0
        disp(ii) = sol(index);
    else
        disp(ii) = g_data(x_coor(ii), y_coor(ii));
    end
end

timing.reconstruction = toc(t_phase);

% error evaluation
t_phase = tic;
[err_L2, err_H1, err_H1_semi] = compute_error( ...
    IEN, x_coor, y_coor, disp, exact, exact_x, exact_y);
timing.error = toc(t_phase);
timing.total = toc(t_total);

% Report K storage separately from factorization and temporary memory.
k_info = whos('K');
timing.matrix_bytes = k_info.bytes;

fprintf('L2 error          = %.8e\n', err_L2);
fprintf('H1 error          = %.8e\n', err_H1);
fprintf('H1 seminorm error = %.8e\n', err_H1_semi);

fprintf('\nTiming (seconds, excluding output and visualization)\n');
fprintf('Mesh and equation setup = %.6f\n', timing.mesh);
fprintf('Volume assembly         = %.6f\n', timing.volume_assembly);
fprintf('Boundary assembly       = %.6f\n', timing.boundary_assembly);
fprintf('Linear solve            = %.6f\n', timing.solve);
fprintf('Solution reconstruction = %.6f\n', timing.reconstruction);
fprintf('Error evaluation        = %.6f\n', timing.error);
fprintf('Total                   = %.6f\n', timing.total);
fprintf('K storage               = %.3f MiB\n', timing.matrix_bytes / 1024^2);

% visualization
trisurf(IEN, x_coor, y_coor, disp);
shading interp;
colormap jet;
axis equal;
view(2);

% EOF