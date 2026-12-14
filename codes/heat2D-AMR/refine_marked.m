function [fine, parent] = refine_marked(mesh, marked)
%REFINE_MARKED Conforming newest-vertex bisection (NVB), no hanging nodes.
% Each row [v1,v2,v3] has reference edge [v1,v2]. Its children are
% [v3,v1,m12] and [v2,v3,m12], with inherited reference edges [v3,v1]
% and [v2,v3]. Never relabel children by their longest edge.
% Closure: whenever a non-reference edge is split, split the reference
% edge too. Apply up to two generations to honour all old split edges.
% All triangles sharing an edge use the SAME midpoint node.
t=mesh.tri; nt=size(t,1); p=mesh.coords;
if isempty(marked), fine=mesh; parent=(1:nt)'; return; end
assert(all(marked>=1 & marked<=nt & marked==round(marked)), ...
    'marked must contain element indices.');
topo=mesh_edges(mesh); e2e=topo.elem2edge;
split=false(size(topo.edges,1),1);
split(e2e(marked,1))=true;
while true
    need=any(reshape(split(e2e),size(e2e)),2) & ~split(e2e(:,1));
    if ~any(need), break; end
    split(e2e(need,1))=true;
end
ids=find(split); np=size(p,1);
mid=zeros(size(split)); mid(ids)=np+(1:numel(ids));
edge=topo.edges(ids,:);
fine=mesh;
fine.coords=[p;0.5*(p(edge(:,1),:)+p(edge(:,2),:))];
newt=zeros(4*nt,3); parent=zeros(4*nt,1); nnew=0;
for e=1:nt
    v=t(e,:); m=mid(e2e(e,:));
    if m(1)==0
        children=v;
    else
        % First bisect [v1,v2]. Then split the inherited reference edges
        % of the children if they belong to the global split-edge set.
        if m(3)>0
            left=[m(1),v(3),m(3); v(1),m(1),m(3)];
        else
            left=[v(3),v(1),m(1)];
        end
        if m(2)>0
            right=[m(1),v(2),m(2); v(3),m(1),m(2)];
        else
            right=[v(2),v(3),m(1)];
        end
        children=[left;right];
    end
    n=size(children,1); ind=nnew+(1:n);
    newt(ind,:)=children; parent(ind)=e; nnew=nnew+n;
end
fine.tri=newt(1:nnew,:); parent=parent(1:nnew);
fine.edge_dirichlet=split_boundary(mesh.edge_dirichlet,topo.edges,mid);
fine.edge_neumann=split_boundary(mesh.edge_neumann,topo.edges,mid);
end

function out = split_boundary(bd,edges,mid)
% A child's boundary type is inherited exactly from its parent edge.
if isempty(bd), out=zeros(0,2); return; end
[ok,id]=ismember(sort(bd,2),edges,'rows');
assert(all(ok),'Unknown boundary edge.');
m=mid(id); cut=m>0;
out=[bd(~cut,:);bd(cut,1),m(cut);m(cut),bd(cut,2)];
end
