clear all; clc;

kappa = 1.0; % material parameter

exact   = @(x,y) sin(4*pi*x)*cos(2*y);
exact_x = @(x,y) 4*pi*cos(4*pi*x)*cos(2*y);
exact_y = @(x,y) -2*sin(4*pi*x)*sin(2*y);

g_data  = @(x,y) exact(x,y);
h_data = @(x,y) -exact_x(x,y);
f = @(x,y) (16*pi*pi+4)*sin(4*pi*x)*cos(2*y);

mesh = read_gmsh_mesh('../../gmsh-files/square_100.m');

IEN = mesh.tri;
x_coor = mesh.coords(:,1);
y_coor = mesh.coords(:,2);

n_el = size(IEN,1);
n_en = size(IEN,2);
n_np = size(x_coor,1);

dir_nodes = unique(mesh.edge_dirichlet)';
free_nodes = setdiff(1:n_np, dir_nodes);

n_eq = length(free_nodes);

% quadrature rule
n_int = 3;
[xi, eta, weight] = Gauss_tri(n_int);

% Reference triangle basis functions and derivatives at quadrature points.
N_tri = zeros(n_en, n_int);
dN_tri_xi = zeros(n_en, n_int);
dN_tri_eta = zeros(n_en, n_int);
for ll = 1 : n_int
    for aa = 1 : n_en
        N_tri(aa, ll) = Tri(aa, xi(ll), eta(ll));
        [dN_tri_xi(aa, ll), dN_tri_eta(aa, ll)] = ...
            Tri_grad(aa, xi(ll), eta(ll));
    end
end

ID = zeros(n_np, 1);
ID(free_nodes) = 1 : n_eq;
LM = ID(IEN);

% Store the row, column, and value of each free-DOF contribution.
max_entries = n_el * n_en^2;
I = zeros(max_entries, 1);
J = zeros(max_entries, 1);
V = zeros(max_entries, 1);
counter = 0;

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
            x_l = x_l + x_ele(aa) * N_tri(aa, ll);
            y_l = y_l + y_ele(aa) * N_tri(aa, ll);
            Na_xi = dN_tri_xi(aa, ll);
            Na_eta = dN_tri_eta(aa, ll);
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
            Na = N_tri(aa, ll);
            Na_xi = dN_tri_xi(aa, ll);
            Na_eta = dN_tri_eta(aa, ll);
            Na_x = (Na_xi * dy_deta - Na_eta * dy_dxi) / detJ;
            Na_y = (-Na_xi * dx_deta + Na_eta * dx_dxi) / detJ;
            f_ele(aa) = f_ele(aa) + weight(ll) * Na * f(x_l, y_l) * detJ;
            for bb = 1 : n_en
                Nb_xi = dN_tri_xi(bb, ll);
                Nb_eta = dN_tri_eta(bb, ll);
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
                    counter = counter + 1;
                    I(counter) = PP;
                    J(counter) = QQ;
                    V(counter) = k_ele(aa, bb);
                else
                    nodeQ = IEN(ee, bb);
                    F(PP) = F(PP) - k_ele(aa, bb) * ...
                        g_data(x_coor(nodeQ), y_coor(nodeQ));
                end
            end
        end
    end

end

% sparse sums contributions with the same row and column indices.
K = sparse(I(1:counter), J(1:counter), V(1:counter), n_eq, n_eq);

IEN_h = mesh.edge_neumann;
n_el_h = size(IEN_h, 1);
n_en_h = size(IEN_h, 2);
n_int_h = 3;
[ss, ww] = Gauss_1D(n_int_h, -1, 1);

% Reference edge basis functions and derivatives at quadrature points.
N_edge = zeros(n_en_h, n_int_h);
dN_edge = zeros(n_en_h, n_int_h);
for ll = 1 : n_int_h
    for aa = 1 : n_en_h
        N_edge(aa, ll) = PolyShape(1, aa, ss(ll), 0);
        dN_edge(aa, ll) = PolyShape(1, aa, ss(ll), 1);
    end
end

for ee = 1 : n_el_h
    x_ele = x_coor(IEN_h(ee,:));
    y_ele = y_coor(IEN_h(ee,:));

    for ll = 1 : n_int_h
        x_l = 0.0; y_l = 0.0;
        dx_ds = 0.0; dy_ds = 0.0;
        for aa = 1 : n_en_h
            x_l = x_l + x_ele(aa) * N_edge(aa, ll);
            y_l = y_l + y_ele(aa) * N_edge(aa, ll);
            dx_ds = dx_ds + x_ele(aa) * dN_edge(aa, ll);
            dy_ds = dy_ds + y_ele(aa) * dN_edge(aa, ll);
        end

        detJ = sqrt(dx_ds * dx_ds + dy_ds * dy_ds);

        for aa = 1 : n_en_h
            PP = ID(IEN_h(ee,aa));
            if PP > 0
                F(PP) = F(PP) + ww(ll) * detJ *...
                    N_edge(aa, ll) * h_data(x_l, y_l);
            end
        end   
    end
end

sol = K \ F;

disp = zeros(n_np,1);
for ii = 1 : n_np
    index = ID(ii);
    if index > 0
        disp(ii) = sol(index);
    else
        disp(ii) = g_data(x_coor(ii), y_coor(ii));
    end
end

% error evaluation
[err_L2, err_H1, err_H1_semi] = compute_error( ...
    IEN, x_coor, y_coor, disp, exact, exact_x, exact_y);

fprintf('L2 error          = %.8e\n', err_L2);
fprintf('H1 error          = %.8e\n', err_H1);
fprintf('H1 seminorm error = %.8e\n', err_H1_semi);

% visualization
trisurf(IEN, x_coor, y_coor, disp);
shading interp;
colormap jet;
axis equal;
view(2);

% EOF