function [L2,H1semi] = compute_errors(mesh,u,data,n_quad)
%COMPUTE_ERRORS Optional exact-solution diagnostics, never used to mark.
if nargin<4, n_quad=19; end
L2=NaN; H1semi=NaN;
if ~isfield(data,'exact') || isempty(data.exact), return; end
havegrad=isfield(data,'exact_x') && ~isempty(data.exact_x) && ...
    isfield(data,'exact_y') && ~isempty(data.exact_y);
p=mesh.coords; t=mesh.tri;
[area,gx,gy]=p1_geometry(mesh);
[xi,eta,w]=Gauss_tri(n_quad); N=[xi,eta,1-xi-eta];
err0=0; err1=0;
for e=1:size(t,1)
    nodes=t(e,:); xy=N*p(nodes,:); uh=N*u(nodes);
    uq=arrayfun(data.exact,xy(:,1),xy(:,2));
    err0=err0+2*area(e)*sum(w.*(uh-uq).^2);
    if havegrad
        ux=gx(e,:)*u(nodes); uy=gy(e,:)*u(nodes);
        ex=arrayfun(data.exact_x,xy(:,1),xy(:,2));
        ey=arrayfun(data.exact_y,xy(:,1),xy(:,2));
        err1=err1+2*area(e)*sum(w.*((ux-ex).^2+(uy-ey).^2));
    end
end
L2=sqrt(err0);
if havegrad, H1semi=sqrt(err1); end
end
