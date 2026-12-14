function topo = mesh_edges(mesh)
%MESH_EDGES Global edge IDs; local order [1,2], [2,3], [3,1].
t = mesh.tri; nt = size(t,1);
raw = [t(:,[1 2]);t(:,[2 3]);t(:,[3 1])];
[edges,~,ids] = unique(sort(raw,2),'rows');
owner = repmat((1:nt)',3,1);
ne = size(edges,1);
topo.edges = edges;
topo.elem2edge = reshape(ids,nt,3);
topo.count = accumarray(ids,1,[ne,1]);
topo.first = accumarray(ids,owner,[ne,1],@min);
topo.last = accumarray(ids,owner,[ne,1],@max);
p = mesh.coords;
v = p(edges(:,2),:)-p(edges(:,1),:);
topo.length = sqrt(sum(v.^2,2));
% A common normal for each edge. Flip boundary normals to point outward.
normal = [v(:,2),-v(:,1)]./topo.length(:,[1 1]);
mid = 0.5*(p(edges(:,1),:)+p(edges(:,2),:));
c = (p(t(:,1),:)+p(t(:,2),:)+p(t(:,3),:))/3;
flip = sum(normal.*(c(topo.first,:)-mid),2)>0;
normal(flip,:)=-normal(flip,:);
topo.normal = normal;
end
