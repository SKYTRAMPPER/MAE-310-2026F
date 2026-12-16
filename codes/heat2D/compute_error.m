function [err_L2,err_H1,err_H1_semi] = compute_error( ...
    IEN,x_coor,y_coor,uh,exact,exact_x,exact_y)
% Compute absolute L2 error, full H1 error, and H1 seminorm error.
% P1 triangular elements, using an independent 37-point triangle rule.
% exact, exact_x and exact_y are scalar function handles of (x,y).

if size(IEN,2) ~= 3
    error('compute_error: only P1 triangles are supported.');
end

x_coor = x_coor(:);
y_coor = y_coor(:);
uh = uh(:);

n_int = 37;
[xi,eta,weight] = Gauss_tri(n_int);

% Reference shape functions and derivatives at the quadrature points.
N_ref = zeros(n_int,3);
dN_ref = zeros(3,2,n_int);
for ll = 1 : n_int
    for aa = 1 : 3
        N_ref(ll,aa) = Tri(aa,xi(ll),eta(ll));
        [dN_ref(aa,1,ll),dN_ref(aa,2,ll)] = ...
            Tri_grad(aa,xi(ll),eta(ll));
    end
end

L2_sq = 0.0;
H1_semi_sq = 0.0;

for ee = 1 : size(IEN,1)
    nodes = IEN(ee,:).';
    xy = [x_coor(nodes), y_coor(nodes)];
    ue = uh(nodes);

    for ll = 1 : n_int
        N = N_ref(ll,:);
        dN = dN_ref(:,:,ll);

        % Physical quadrature point, Jacobian and physical gradients.
        xq = N * xy;
        J = xy.' * dN;
        detJ = det(J);
        if ~(detJ > 0)
            error('Wrong Jacobian at element %d, qp %d.',ee,ll);
        end

        uh_q = N * ue;
        grad_uh = ue.' * (dN / J);

        e = exact(xq(1),xq(2)) - uh_q;
        ex = exact_x(xq(1),xq(2)) - grad_uh(1);
        ey = exact_y(xq(1),xq(2)) - grad_uh(2);

        dOmega = weight(ll) * detJ;
        L2_sq = L2_sq + dOmega * e^2;
        H1_semi_sq = H1_semi_sq + dOmega * (ex^2 + ey^2);
    end
end

err_L2 = sqrt(L2_sq);
err_H1_semi = sqrt(H1_semi_sq);
err_H1 = sqrt(L2_sq + H1_semi_sq);
end

% EOF