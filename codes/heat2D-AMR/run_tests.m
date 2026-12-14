function results = run_tests()
%RUN_TESTS Numerical/invariant checks. No graphics and no external mesh.
fprintf('Running 2D AMR checks...\n');

% 1. Reference quadrature: constants and degree-2 monomials.
for nq=[3 6 19 37]
    [x,y,w]=Gauss_tri(nq);
    assert(abs(sum(w)-0.5)<1e-12);
    assert(abs(sum(w.*x.^2)-1/12)<1e-12);
    assert(abs(sum(w.*x.*y)-1/24)<1e-12);
end

% 2. Repeated genuinely local refinement: area, labels, nondegeneracy,
% conformity, parent coverage and midpoint uniqueness.
mesh=prepare_mesh(make_demo_mesh(16));
s0=check_mesh(mesh); dlen=boundary_length(mesh,mesh.edge_dirichlet);
nlen=boundary_length(mesh,mesh.edge_neumann);
minq=s0.min_quality;
for k=1:14
    c=(mesh.coords(mesh.tri(:,1),:)+mesh.coords(mesh.tri(:,2),:)+ ...
       mesh.coords(mesh.tri(:,3),:))/3;
    [~,idx]=min(sum((c-repmat([0.71,0.13],size(c,1),1)).^2,2));
    coarse=mesh; [mesh,parent]=refine_marked(mesh,idx);
    st=check_mesh(mesh); minq=min(minq,st.min_quality);
    assert(abs(st.area-s0.area)<1e-12);
    assert(abs(boundary_length(mesh,mesh.edge_dirichlet)-dlen)<1e-12);
    assert(abs(boundary_length(mesh,mesh.edge_neumann)-nlen)<1e-12);
    assert(size(unique(mesh.coords,'rows'),1)==size(mesh.coords,1));
    a0=p1_geometry(coarse); a1=p1_geometry(mesh);
    assert(max(abs(accumarray(parent,a1)-a0))<1e-12);
end
assert(minq>0.02,'Repeated refinement generated poor-quality triangles.');

% 3. Nonzero mixed-BC affine patch test, several kappa values.
% Checks nonhomogeneous Dirichlet elimination and Neumann sign/normals.
data.exact=@(x,y) 1+2*x-3*y;
data.exact_x=@(x,y) 2; data.exact_y=@(x,y) -3;
data.g=data.exact; data.f=@(x,y) 0;
for kap=[0.01 1 100]
    data.kappa=kap;
    data.h=@(x,y,nx,ny) kap*(2*nx-3*ny);
    [u,info]=solve_poisson_p1(mesh,data);
    err=max(abs(u-arrayfun(data.exact,mesh.coords(:,1),mesh.coords(:,2))));
    assert(err<1e-10,'Affine mixed-BC patch test failed.');
    assert(info.relative_residual<1e-11);
    eta2=estimate_residual(mesh,u,data);
    assert(sqrt(sum(eta2))<1e-9,'Affine residual should vanish.');
end

% 4. Dorfler bulk/minimality and zero handling.
v=[0.1;0.7;0.05;0.15]; marked=mark_dorfler(v,0.8);
assert(sum(v(marked))>=0.8*sum(v));
assert(sum(v(marked(1:end-1)))<0.8*sum(v));
assert(isempty(mark_dorfler(zeros(4,1),0.5)));

% 5. Smooth manufactured solution, exactly the original driver's PDE.
mesh0=prepare_mesh(make_demo_mesh(16));
data.kappa=1;
data.exact=@(x,y) sin(5*x).*cos(y);
data.exact_x=@(x,y) 5*cos(5*x).*cos(y);
data.exact_y=@(x,y) -sin(5*x).*sin(y);
data.f=@(x,y) 26*sin(5*x).*cos(y); data.g=data.exact;
data.h=@(x,y,nx,ny) data.exact_x(x,y).*nx+data.exact_y(x,y).*ny;
opts=struct('max_steps',12,'max_elements',30000,'relative_tol',0, ...
    'tol_est',0,'verbose',true);
[mesh,u,h,eta2,info]=adaptive_poisson(mesh0,data,opts);
assert(h.L2(end)<0.2*h.L2(1),'L2 convergence check failed.');
assert(h.H1semi(end)<0.4*h.H1semi(1),'H1 convergence check failed.');
assert(h.estimator(end)<0.4*h.estimator(1),'Estimator convergence check failed.');
assert(numel(u)==size(mesh.coords,1) && numel(eta2)==size(mesh.tri,1));
assert(info.relative_residual<1e-10);

% 6. Removing exact solution must leave AMR functional.
unknown=rmfield(data,{'exact','exact_x','exact_y'});
opts.max_steps=2; opts.verbose=false;
[~,~,h_unknown]=adaptive_poisson(mesh0,unknown,opts);
assert(all(isnan(h_unknown.L2)) && numel(h_unknown.step)==2);

% 7. A rejected refinement must return the last SOLVED mesh.
opts.max_steps=3; opts.max_elements=size(mesh0.tri,1)+1;
[mcap,ucap,hcap,ecap]=adaptive_poisson(mesh0,data,opts);
assert(numel(hcap.step)==1 && numel(ucap)==size(mcap.coords,1));
assert(numel(ecap)==size(mcap.tri,1));

% 8. Localized forcing: assess whether refinement concentrates locally.
% A Gaussian exact solution produces f analytically, without boundary-layer
% assumptions. Use the same mixed boundary tags on the polygonal disk.
beta=70; cx=0.35; cy=0.2;
gauss=@(x,y) exp(-beta*((x-cx).^2+(y-cy).^2));
peak.kappa=1; peak.exact=gauss; peak.g=gauss;
peak.exact_x=@(x,y) -2*beta*(x-cx).*gauss(x,y);
peak.exact_y=@(x,y) -2*beta*(y-cy).*gauss(x,y);
peak.f=@(x,y) (4*beta-4*beta^2*((x-cx).^2+(y-cy).^2)).*gauss(x,y);
peak.h=@(x,y,nx,ny) peak.exact_x(x,y).*nx+peak.exact_y(x,y).*ny;
opts.max_steps=10; opts.max_elements=30000;
[mp,~,hp]=adaptive_poisson(mesh0,peak,opts);
[ap,~,~,~]=p1_geometry(mp);
c=(mp.coords(mp.tri(:,1),:)+mp.coords(mp.tri(:,2),:)+mp.coords(mp.tri(:,3),:))/3;
r2=(c(:,1)-cx).^2+(c(:,2)-cy).^2;
assert(mean(ap(r2<0.2^2))<0.3*mean(ap(r2>0.6^2)), ...
    'Refinement did not concentrate around the Gaussian peak.');
assert(hp.H1semi(end)<0.5*hp.H1semi(1));

results.smooth=h; results.peak=hp; results.min_quality=minq;
results.final_relative_residual=info.relative_residual;
fprintf('All checks passed. Min quality in local refinement: %.4g\n',minq);
fprintf('Smooth final: %d triangles, L2=%.6e, H1-semi=%.6e, eta=%.6e\n', ...
    h.elements(end),h.L2(end),h.H1semi(end),h.estimator(end));
end

function L=boundary_length(mesh,edges)
v=mesh.coords(edges(:,2),:)-mesh.coords(edges(:,1),:);
L=sum(sqrt(sum(v.^2,2)));
end
