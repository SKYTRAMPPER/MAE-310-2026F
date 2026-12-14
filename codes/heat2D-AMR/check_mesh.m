function stats = check_mesh(mesh)
%CHECK_MESH Verify orientation, incidence and complete boundary tagging.
% An unmatched interior edge (e.g. from hanging nodes) is rejected because
% all topological boundary edges must match the supplied boundary lists.
[area,~,~,diam] = p1_geometry(mesh);
assert(all(area > 32*eps*diam.^2),'Degenerate / nearly collinear triangle.');
assert(size(unique(sort(mesh.tri,2),'rows'),1)==size(mesh.tri,1), ...
    'Duplicate triangle.');
topo=mesh_edges(mesh);
assert(all(topo.count<=2),'Non-manifold edge (more than two neighbours).');
bd=sort([mesh.edge_dirichlet;mesh.edge_neumann],2);
assert(size(unique(bd,'rows'),1)==size(bd,1), ...
    'Duplicate or overlapping Dirichlet/Neumann edge tags.');
ext=topo.edges(topo.count==1,:);
assert(isequal(sortrows(bd),sortrows(ext)), ...
    ['Boundary tags must cover every exterior edge exactly once. ', ...
     'Check for missing tags, internal tagged edges or hanging nodes.']);
assert(~isempty(mesh.edge_dirichlet), ...
    'Pure Neumann problems need a compatibility check and mean constraint.');
stats.area=sum(area); stats.nelements=size(mesh.tri,1);
stats.nnodes=size(mesh.coords,1);
% Triangle quality = 1 for equilateral triangles; tends to zero if flat.
l=reshape(topo.length(topo.elem2edge),size(topo.elem2edge));
stats.min_quality=min(4*sqrt(3)*area./sum(l.^2,2));
end
