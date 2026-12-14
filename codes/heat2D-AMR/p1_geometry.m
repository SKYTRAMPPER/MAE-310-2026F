function [area, gx, gy, diam] = p1_geometry(mesh)
%P1_GEOMETRY Exact constant physical gradients, one row per element.
p=mesh.coords; t=mesh.tri;
x=p(:,1); y=p(:,2);
x1=x(t(:,1)); x2=x(t(:,2)); x3=x(t(:,3));
y1=y(t(:,1)); y2=y(t(:,2)); y3=y(t(:,3));
d=(x2-x1).*(y3-y1)-(x3-x1).*(y2-y1);
assert(all(d>0),'Mesh contains a non-positive triangle Jacobian.');
area=d/2;
gx=[y2-y3,y3-y1,y1-y2]./d(:,[1 1 1]);
gy=[x3-x2,x1-x3,x2-x1]./d(:,[1 1 1]);
diam=sqrt(max([(x2-x1).^2+(y2-y1).^2, ...
    (x3-x2).^2+(y3-y2).^2,(x1-x3).^2+(y1-y3).^2],[],2));
end
