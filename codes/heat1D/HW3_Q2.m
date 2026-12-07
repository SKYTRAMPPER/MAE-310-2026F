clear all; clc; % clean the memory and the screen

% define the exact solution for verification purposes
exact = @(x) x.^3;
exact_x = @(x) 3*x.^2;

% define the diffusion coefficent function
kappa = @(x) 1+x.^2;

% define the loading and boundary info
f = @(x) -6*x-12*x.^3;  % d(kappa(x) * du(x)/dx)/dx + f = 0
g = exact(1);           %     u(1) = g
h = -exact_x(0);        %  -u,x(0) = h

% Question (b): convergence study for linear elements
n_el_values = 2 : 2 : 16;
h_values = 1 ./ n_el_values;
eL2_b = zeros(size(n_el_values));
eH1_b = zeros(size(n_el_values));
n_int_b = 3;

for ii = 1 : numel(n_el_values)
    [eL2_b(ii), eH1_b(ii)] = para_solver(n_int_b, 1, n_el_values(ii), ...
        exact, exact_x, kappa, f, g, h);
end

fitL2_b = polyfit(log(h_values), log(eL2_b), 1);
fitH1_b = polyfit(log(h_values), log(eH1_b), 1);

fprintf('\nQuestion (b): linear elements\n');
fprintf('  n_el          h       relative L2       relative H1\n');
results_b = [n_el_values; h_values; eL2_b; eH1_b];
fprintf('%6d   %8.5f      %12.6e      %12.6e\n', results_b);
fprintf('Fitted L2 slope: %.6f\n', fitL2_b(1));
fprintf('Fitted H1 slope: %.6f\n', fitH1_b(1));

figure(1);
loglog(h_values, eL2_b, 'o-', 'LineWidth', 1.5, 'MarkerSize', 7);
hold on;
loglog(h_values, eH1_b, 's-', 'LineWidth', 1.5, 'MarkerSize', 7);
hold off;
grid on;
xlabel('Mesh size h');
ylabel('Relative error');
title('Question (b): convergence of linear elements');
legend(sprintf('L^2 error, slope = %.3f', fitL2_b(1)), ...
    sprintf('H^1 seminorm error, slope = %.3f', fitH1_b(1)), ...
    'Location', 'best');

% Question (c): repeat the convergence study with higher-order elements.
% A single flattened loop covers both polynomial degrees and all meshes.
degree_values = [2, 3];
eL2_c = zeros(numel(degree_values), numel(n_el_values));
eH1_c = zeros(numel(degree_values), numel(n_el_values));
n_mesh = numel(n_el_values);

for ii = 1 : numel(degree_values) * n_mesh
    degree_id = floor((ii-1) / n_mesh) + 1;
    mesh_id = mod(ii-1, n_mesh) + 1;
    pp = degree_values(degree_id);
    [eL2_c(degree_id, mesh_id), eH1_c(degree_id, mesh_id)] = ...
        para_solver(pp+1, pp, n_el_values(mesh_id), exact, exact_x, ...
        kappa, f, g, h);
end

fitL2_c = zeros(size(degree_values));
fitH1_c = zeros(size(degree_values));
fit_temp = polyfit(log(h_values), log(eL2_c(1,:)), 1);
fitL2_c(1) = fit_temp(1);
fit_temp = polyfit(log(h_values), log(eH1_c(1,:)), 1);
fitH1_c(1) = fit_temp(1);
fit_temp = polyfit(log(h_values), log(eL2_c(2,:)), 1);
fitL2_c(2) = fit_temp(1);
fit_temp = polyfit(log(h_values), log(eH1_c(2,:)), 1);
fitH1_c(2) = fit_temp(1);

fprintf('\nQuestion (c): quadratic and cubic elements\n');
fprintf(' degree   L2 slope   H1 slope   finest-mesh L2   finest-mesh H1\n');
results_c = [degree_values; fitL2_c; fitH1_c; eL2_c(:,end)'; eH1_c(:,end)'];
fprintf('%7d   %8.4f   %8.4f      %12.6e      %12.6e\n', results_c);
fprintf(['For p=3, u=x^3 is represented exactly and the errors are near ', ...
    'machine precision.\n']);
fprintf(['Its fitted slopes are reported for transparency, but they are ', ...
    'dominated by floating-point roundoff and are not reliable ', ...
    'convergence orders.\n']);

figure(2);
loglog(h_values, eL2_c(1,:), 'o-', 'LineWidth', 1.5, 'MarkerSize', 7);
hold on;
loglog(h_values, eH1_c(1,:), 's-', 'LineWidth', 1.5, 'MarkerSize', 7);
loglog(h_values, eL2_c(2,:), '^-', 'LineWidth', 1.5, 'MarkerSize', 7);
loglog(h_values, eH1_c(2,:), 'd-', 'LineWidth', 1.5, 'MarkerSize', 7);
hold off;
grid on;
xlabel('Mesh size h');
ylabel('Relative error');
title('Question (c): convergence of higher-order elements');
legend('p=2, L^2 error', 'p=2, H^1 seminorm error', ...
    'p=3, L^2 error', 'p=3, H^1 seminorm error', ...
    'Location', 'best');

% Additional cubic-element verification with a non-representable solution.
% Unlike u=x^3, u=x^4 does not lie in the cubic finite element space, so
% the expected fourth-order L2 and third-order H1 convergence can be seen.
exact_x4 = @(x) x.^4;
exact_x4_x = @(x) 4*x.^3;
f_x4 = @(x) -12*x.^2 - 20*x.^4;
g_x4 = exact_x4(1);
h_x4 = -exact_x4_x(0);
eL2_x4 = zeros(size(n_el_values));
eH1_x4 = zeros(size(n_el_values));

for ii = 1 : numel(n_el_values)
    [eL2_x4(ii), eH1_x4(ii)] = para_solver(4, 3, n_el_values(ii), ...
        exact_x4, exact_x4_x, kappa, f_x4, g_x4, h_x4);
end

fitL2_x4 = polyfit(log(h_values), log(eL2_x4), 1);
fitH1_x4 = polyfit(log(h_values), log(eH1_x4), 1);
h_fit = logspace(log10(min(h_values)), log10(max(h_values)), 100);

fprintf('\nQuestion (c): cubic-element verification with u=x^4\n');
fprintf('Fitted L2 slope: %.6f (expected 4)\n', fitL2_x4(1));
fprintf('Fitted H1 slope: %.6f (expected 3)\n', fitH1_x4(1));

figure(3);
colorL2 = [0, 0.4470, 0.7410];
colorH1 = [0.8500, 0.3250, 0.0980];
loglog(h_values, eL2_x4, 'o-', 'Color', colorL2, ...
    'LineWidth', 1.5, 'MarkerSize', 7);
hold on;
loglog(h_values, eH1_x4, 's-', 'Color', colorH1, ...
    'LineWidth', 1.5, 'MarkerSize', 7);
loglog(h_fit, exp(polyval(fitL2_x4, log(h_fit))), '--', ...
    'Color', colorL2, 'LineWidth', 1.2);
loglog(h_fit, exp(polyval(fitH1_x4, log(h_fit))), '--', ...
    'Color', colorH1, 'LineWidth', 1.2);
hold off;
grid on;
xlabel('Mesh size h');
ylabel('Relative error');
title('Question (c): cubic elements with temporary exact solution u=x^4');
legend(sprintf('L^2 error, slope = %.3f', fitL2_x4(1)), ...
    sprintf('H^1 seminorm error, slope = %.3f', fitH1_x4(1)), ...
    'L^2 fitted line', 'H^1 fitted line', 'Location', 'best');

% Question (d): effect of quadrature accuracy for cubic elements
quadrature_values = 1 : 6;
n_el_d = 8;
eL2_d = zeros(size(quadrature_values));
eH1_d = zeros(size(quadrature_values));

for ii = 1 : numel(quadrature_values)
    [eL2_d(ii), eH1_d(ii)] = para_solver(quadrature_values(ii), 3, ...
        n_el_d, exact, exact_x, kappa, f, g, h);
end

fprintf('\nQuestion (d): cubic elements with %d elements\n', n_el_d);
fprintf(' Gauss points       relative L2       relative H1\n');
results_d = [quadrature_values; eL2_d; eH1_d];
fprintf('%12d      %12.6e      %12.6e\n', results_d);
fprintf(['Four Gauss points exactly integrate the degree-six element ', ...
    'integrands; additional points should only change roundoff.\n']);

figure(4);
semilogy(quadrature_values, eL2_d, 'o-', 'LineWidth', 1.5, ...
    'MarkerSize', 7);
hold on;
semilogy(quadrature_values, eH1_d, 's-', 'LineWidth', 1.5, ...
    'MarkerSize', 7);
hold off;
grid on;
xlabel('Number of Gauss points');
ylabel('Relative error');
title(sprintf('Question (d): quadrature study for p=3, n_{el}=%d', n_el_d));
legend('L^2 error', 'H^1 seminorm error', 'Location', 'best');

% The solver function
function [eL2, eH1semi, eH1] = para_solver(n_int, pp, n_el, exact, exact_x, kappa, f, g, h)
% input:    number of quadrature point, degree of shape function,
%           number of elements, all functions;
% output:   relative errors

% quadrature rule
[xi, weight] = Gauss(n_int, -1, 1);

% interpolation degree
n_np = pp * n_el + 1;         % number of nodal points
n_en = pp + 1;                % number of element nodes
n_eq = n_np - 1;              % number of equations
x_coor = 0 : 1/(n_el*pp) : 1; % nodal coordinates

IEN = zeros(n_en, n_el);

for aa = 1 : n_en
    for ee = 1 : n_el
        IEN(aa,ee) = (ee-1)*pp + aa;
    end
end

ID = 1 : n_np;
ID(end) = 0;

% allocate zero matrix and zero vector
K = spalloc(n_eq, n_eq, min(n_eq^2, (2*pp + 1)*n_eq));
F = zeros(n_eq, 1);

for ee = 1 : n_el
    k_ele = zeros(n_en, n_en);
    f_ele = zeros(n_en, 1);
    x_ele(:) = x_coor(IEN(:,ee));

    for ll = 1 : n_int
        dx_dxi = 0.0;
        x_qua  = 0.0;
        for aa = 1 : n_en
            x_qua  = x_qua  + x_ele(aa) * PolyShape(pp, aa, xi(ll), 0);
            dx_dxi = dx_dxi + x_ele(aa) * PolyShape(pp, aa, xi(ll), 1);
        end
        dxi_dx = 1.0 / dx_dxi;

        for aa = 1 : n_en
            f_ele(aa) = f_ele(aa) + weight(ll) * PolyShape(pp, aa, xi(ll), 0) * ...
                f(x_qua) * dx_dxi;

            for bb = 1 : n_en
                k_ele(aa,bb) = k_ele(aa,bb) + weight(ll) * ...
                    PolyShape(pp, aa, xi(ll), 1) * PolyShape(pp, bb, xi(ll), 1) * kappa(x_qua) *...
                    dxi_dx;
            end
        end
    end  % end of quadrature

    for aa = 1 : n_en
        PP = ID(IEN(aa, ee));
        if PP > 0
            F(PP) = F(PP) + f_ele(aa);

            for bb = 1 : n_en
                QQ = ID(IEN(bb, ee));
                if QQ > 0
                    K(PP,QQ) = K(PP,QQ) + k_ele(aa,bb);
                else
                    F(PP) = F(PP) - k_ele(aa,bb)*g;
                end
            end
        end
    end
end 

F(1) = F(1) + kappa(0) * h;

uh_temp = K \ F; % solve K uh = F linear system

uh = [uh_temp; g];

% calculate relative L2, H1 seminorm, and full H1 errors
n_int = 6;
[xi, weight] = Gauss(n_int, -1, 1);

errL2sq = 0.0; normL2sq = 0.0;
errH1semiSq = 0.0; normH1semiSq = 0.0;
for ee = 1 : n_el
    x_ele(:) = x_coor(IEN(:,ee));
    u_ele(:) = uh(IEN(:,ee));

    for ll = 1 : n_int
        x = 0.0; dx_dxi = 0.0;
        uh_q = 0.0; duh_dxi = 0.0;
        for aa = 1 : n_en
            N = PolyShape(pp, aa, xi(ll), 0);
            dN_dxi = PolyShape(pp, aa, xi(ll), 1);
            x = x + x_ele(aa) * N;
            dx_dxi = dx_dxi + x_ele(aa) * dN_dxi;
            uh_q = uh_q + u_ele(aa) * N;
            duh_dxi = duh_dxi + u_ele(aa) * dN_dxi;
        end
        duh_q = duh_dxi / dx_dxi;
        dV = weight(ll) * dx_dxi;
        u_exact = exact(x);
        du_exact = exact_x(x);

        errL2sq = errL2sq + (uh_q - u_exact)^2 * dV;
        normL2sq = normL2sq + u_exact^2 * dV;
        errH1semiSq = errH1semiSq + (duh_q - du_exact)^2 * dV;
        normH1semiSq = normH1semiSq + du_exact^2 * dV;
    end
end

% Relative errors require nonzero exact-solution norms.
assert(normL2sq > 0, 'Relative L2 error requires a nonzero exact-solution norm.');
assert(normH1semiSq > 0, ...
    'Relative H1 seminorm error requires a nonzero exact-derivative norm.');

eL2 = sqrt(errL2sq / normL2sq);
eH1semi = sqrt(errH1semiSq / normH1semiSq);
eH1 = sqrt((errL2sq + errH1semiSq) / (normL2sq + normH1semiSq));
end

% EOF
