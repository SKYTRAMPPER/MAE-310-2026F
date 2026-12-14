function [u, info] = solve_poisson_p1(mesh, data, n_quad, n_edge_quad)
%SOLVE_POISSON_P1 Assemble sparse stiffness/load and impose mixed BCs.
% kappa is a positive spatially constant scalar.
if nargin<3, n_quad=19; end
if nargin<4, n_edge_quad=3; end
assert(isscalar(data.kappa) && isfinite(data.kappa) && data.kappa>0, ...
    'This implementation requires constant positive scalar kappa.');
p=mesh.coords; t=mesh.tri; nt=size(t,1); np=size(p,1);
[area,gx,gy]=p1_geometry(mesh);
[xi,eta,w]=Gauss_tri(n_quad);
N=[xi,eta,1-xi-eta];
I=zeros(9*nt,1); J=I; V=I; load=zeros(nt,3);
for e=1:nt
    nodes=t(e,:); xy=N*p(nodes,:);
    % arrayfun accepts the scalar function handles used in the old driver.
    fq=arrayfun(data.f,xy(:,1),xy(:,2));
    load(e,:)=(2*area(e)*(N'*(w.*fq)))';
    Ke=data.kappa*area(e)*(gx(e,:)'*gx(e,:)+gy(e,:)'*gy(e,:));
    [ii,jj]=ndgrid(nodes,nodes); r=9*(e-1)+(1:9);
    I(r)=ii(:); J(r)=jj(:); V(r)=Ke(:);
end
A=sparse(I,J,V,np,np);
b=accumarray(t(:),load(:),[np,1]);

% Neumann data h = kappa*grad(u).n, hence a POSITIVE boundary load.
topo=mesh_edges(mesh);
[ok,edgeID]=ismember(sort(mesh.edge_neumann,2),topo.edges,'rows');
assert(all(ok),'Unknown Neumann edge.');
[s,we]=Gauss_1D(n_edge_quad,-1,1);
B=[(1-s)/2,(1+s)/2];
for k=1:numel(edgeID)
    id=edgeID(k); nodes=mesh.edge_neumann(k,:);
    xy=B*p(nodes,:); n=topo.normal(id,:);
    hq=arrayfun(@(x,y) data.h(x,y,n(1),n(2)),xy(:,1),xy(:,2));
    be=topo.length(id)/2*(B'*(we.*hq));
    b(nodes)=b(nodes)+be;
end

dir=unique(mesh.edge_dirichlet(:)); free=setdiff((1:np)',dir);
u=zeros(np,1); u(dir)=arrayfun(data.g,p(dir,1),p(dir,2));
rhs=b(free)-A(free,dir)*u(dir);
u(free)=A(free,free)\rhs;
info.ID=zeros(np,1); info.ID(free)=1:numel(free);
info.LM=reshape(info.ID(t),size(t));
info.nfree=numel(free);
info.relative_residual=norm(A(free,:)*u-b(free))/max(norm(rhs),1);
ue=reshape(u(t),size(t));
info.grad=[sum(gx.*ue,2),sum(gy.*ue,2)];
end
