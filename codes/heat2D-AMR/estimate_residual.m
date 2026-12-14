function [eta2, parts] = estimate_residual(mesh, u, data, n_quad, n_edge_quad)
%ESTIMATE_RESIDUAL Squared element indicators for constant-kappa P1 FEM.
% eta_K^2 = h_K^2/kappa * ||f||_K^2
%   + 1/2 sum_{E interior} h_E/kappa * ||jump(kappa grad uh.n)||_E^2
%   + sum_{E Neumann} h_E/kappa * ||h-kappa grad uh.n||_E^2.
% Interior contributions are split equally between their two neighbours.
% grad(uh) is constant in each element, so div(kappa*grad(uh))=0 there.
% No exact solution is used. Dirichlet interpolation and geometry errors
% are NOT included; eta is an indicator, not a certified upper bound.
if nargin<4, n_quad=19; end
if nargin<5, n_edge_quad=3; end
p=mesh.coords; t=mesh.tri; nt=size(t,1); kap=data.kappa;
[area,gx,gy,diam]=p1_geometry(mesh);
ue=reshape(u(t),size(t));
grad=[sum(gx.*ue,2),sum(gy.*ue,2)];
[xi,eta,w]=Gauss_tri(n_quad); N=[xi,eta,1-xi-eta];
parts.volume=zeros(nt,1); parts.jump=zeros(nt,1); parts.neumann=zeros(nt,1);
for e=1:nt
    xy=N*p(t(e,:),:); fq=arrayfun(data.f,xy(:,1),xy(:,2));
    parts.volume(e)=diam(e)^2/kap * 2*area(e)*sum(w.*fq.^2);
end
topo=mesh_edges(mesh);
int=find(topo.count==2);
e1=topo.first(int); e2=topo.last(int);
jump=kap*sum((grad(e1,:)-grad(e2,:)).*topo.normal(int,:),2);
val=topo.length(int).^2/kap.*jump.^2;
parts.jump=accumarray([e1;e2],[val;val]/2,[nt,1]);
[ok,ids]=ismember(sort(mesh.edge_neumann,2),topo.edges,'rows');
assert(all(ok),'Unknown Neumann edge.');
[s,we]=Gauss_1D(n_edge_quad,-1,1); B=[(1-s)/2,(1+s)/2];
for k=1:numel(ids)
    id=ids(k); e=topo.first(id); n=topo.normal(id,:);
    xy=B*p(mesh.edge_neumann(k,:),:);
    hq=arrayfun(@(x,y) data.h(x,y,n(1),n(2)),xy(:,1),xy(:,2));
    flux=kap*dot(grad(e,:),n);
    parts.neumann(e)=parts.neumann(e)+topo.length(id)^2/(2*kap)* ...
        sum(we.*(hq-flux).^2);
end
eta2=parts.volume+parts.jump+parts.neumann;
assert(all(isfinite(eta2) & eta2>=0),'Invalid squared indicator.');
end
