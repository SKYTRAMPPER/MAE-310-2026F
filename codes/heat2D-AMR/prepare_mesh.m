function mesh = prepare_mesh(mesh)
%PREPARE_MESH Initialize a conforming P1 triangular mesh for NVB.
% Only call at INITIALIZATION. Reordering refined triangles would erase
% their inherited reference-edge labels.
if isfield(mesh,'quad') && ~isempty(mesh.quad)
    error('AMR supports 3-node triangles only; export a triangular mesh.');
end
assert(size(mesh.coords,2)==2 && all(isfinite(mesh.coords(:))), ...
    'coords must be finite N-by-2 coordinates.');
assert(~isempty(mesh.tri) && size(mesh.tri,2)==3, 'No P1 triangles found.');
fields = {'edge_dirichlet','edge_neumann'};
for j=1:2
    if ~isfield(mesh,fields{j}) || isempty(mesh.(fields{j}))
        mesh.(fields{j}) = zeros(0,2);
    end
    assert(size(mesh.(fields{j}),2)==2,'Boundary edges must be M-by-2.');
end
ind = [mesh.tri(:); mesh.edge_dirichlet(:); mesh.edge_neumann(:)];
assert(all(ind>=1 & ind<=size(mesh.coords,1) & ind==round(ind)), ...
    'Invalid node indices.');
used = unique(mesh.tri(:));
map = zeros(size(mesh.coords,1),1); map(used)=1:numel(used);
mesh.coords = mesh.coords(used,:);
mesh.tri = reshape(map(mesh.tri),size(mesh.tri));
for j=1:2
    b = mesh.(fields{j});
    assert(all(map(b(:))>0),'A tagged edge uses a node outside the domain.');
    mesh.(fields{j}) = reshape(map(b),size(b));
end
t = mesh.tri; p = mesh.coords;
a = p(t(:,2),:)-p(t(:,1),:); b = p(t(:,3),:)-p(t(:,1),:);
d = a(:,1).*b(:,2)-a(:,2).*b(:,1);
bad = d<0; t(bad,[2 3]) = t(bad,[3 2]);
mesh.tri=t;
check_mesh(mesh);
% Longest INITIAL edge becomes [v1,v2], using cyclic permutations only.
len2 = [sum((p(t(:,2),:)-p(t(:,1),:)).^2,2), ...
        sum((p(t(:,3),:)-p(t(:,2),:)).^2,2), ...
        sum((p(t(:,1),:)-p(t(:,3),:)).^2,2)];
[~,j] = max(len2,[],2);
t(j==2,:) = t(j==2,[2 3 1]);
t(j==3,:) = t(j==3,[3 1 2]);
mesh.tri=t;
end
