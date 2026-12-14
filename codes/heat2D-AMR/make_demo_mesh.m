function mesh = make_demo_mesh(n)
%MAKE_DEMO_MESH Coarse polygonal disk with two rings; no external mesher.
if nargin < 1, n = 16; end
assert(n >= 8 && mod(n,4)==0, 'Use n >= 8 divisible by 4.');
a = (0:n-1)'*2*pi/n;
mesh.coords = [0,0; 0.5*cos(a),0.5*sin(a); cos(a),sin(a)];
mesh.tri = zeros(3*n,3);
for j = 1:n
    k = mod(j,n)+1;
    i = j+1; ip = k+1; o = n+j+1; op = n+k+1;
    mesh.tri(3*j-2,:) = [1 i ip];
    mesh.tri(3*j-1,:) = [i o op];
    mesh.tri(3*j,:)   = [i op ip];
end
bd = [(n+2:2*n+1)', [n+3:2*n+1,n+2]'];
xmid = 0.5*(mesh.coords(bd(:,1),1)+mesh.coords(bd(:,2),1));
mesh.edge_dirichlet = bd(xmid < 0,:);
mesh.edge_neumann = bd(xmid >= 0,:);
mesh.quad = zeros(0,4);
end
