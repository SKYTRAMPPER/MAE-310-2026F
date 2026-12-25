clear all; clc;

% Timing excludes workspace clearing, printed output, and visualization.
t_total = tic;

kappa = 1.0; % material parameter

exact   = @(x,y) sin(4*pi*x).*cos(2*y);
exact_x = @(x,y) 4*pi*cos(4*pi*x).*cos(2*y);
exact_y = @(x,y) -2*sin(4*pi*x).*sin(2*y);

g_data  = @(x,y) exact(x,y);
h_data = @(x,y) -exact_x(x,y);
f = @(x,y) (16*pi*pi+4)*sin(4*pi*x).*cos(2*y);

t_phase = tic;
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
timing.mesh = toc(t_phase);

t_phase = tic;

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

    % Evaluate geometry and gradients at all quadrature points.
    x_ele = x_ele(:);
    y_ele = y_ele(:);
    x_l = x_ele.' * N_tri;
    y_l = y_ele.' * N_tri;
    dx_dxi = x_ele.' * dN_tri_xi;
    dx_deta = x_ele.' * dN_tri_eta;
    dy_dxi = y_ele.' * dN_tri_xi;
    dy_deta = y_ele.' * dN_tri_eta;

    detJ = dx_dxi .* dy_deta - dx_deta .* dy_dxi;
    bad_qp = find(detJ <= 0, 1);
    if ~isempty(bad_qp)
        error('wrong Jacobian at element %d, qp %d', ee, bad_qp);
    end

    w_detJ = weight(:).' .* detJ;
    f_l = f(x_l, y_l);

    for aa = 1 : n_en
        Na_x = (dN_tri_xi(aa,:) .* dy_deta ...
            - dN_tri_eta(aa,:) .* dy_dxi) ./ detJ;
        Na_y = (-dN_tri_xi(aa,:) .* dx_deta ...
            + dN_tri_eta(aa,:) .* dx_dxi) ./ detJ;
        f_ele(aa) = sum(w_detJ .* N_tri(aa,:) .* f_l);

        for bb = 1 : n_en
            Nb_x = (dN_tri_xi(bb,:) .* dy_deta ...
                - dN_tri_eta(bb,:) .* dy_dxi) ./ detJ;
            Nb_y = (-dN_tri_xi(bb,:) .* dx_deta ...
                + dN_tri_eta(bb,:) .* dx_dxi) ./ detJ;
            k_ele(aa, bb) = sum(w_detJ .* kappa .* ...
                (Na_x .* Nb_x + Na_y .* Nb_y));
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

timing.volume_assembly = toc(t_phase);

t_phase = tic;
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

    % Evaluate the edge integral at all quadrature points.
    x_ele = x_ele(:);
    y_ele = y_ele(:);
    x_l = x_ele.' * N_edge;
    y_l = y_ele.' * N_edge;
    dx_ds = x_ele.' * dN_edge;
    dy_ds = y_ele.' * dN_edge;
    detJ = sqrt(dx_ds.^2 + dy_ds.^2);
    w_h = ww(:).' .* detJ .* h_data(x_l, y_l);

    for aa = 1 : n_en_h
        PP = ID(IEN_h(ee,aa));
        if PP > 0
            F(PP) = F(PP) + sum(w_h .* N_edge(aa,:));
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