function plot_amr_result(mesh,u,eta2,history)
%PLOT_AMR_RESULT Final adaptive mesh, solution, indicators and convergence.
p=mesh.coords; t=mesh.tri;
figure('Name','2D adaptive P1 FEM','Color','w');
subplot(2,2,1);
triplot(t,p(:,1),p(:,2),'k-'); axis equal tight;
title(sprintf('Adaptive mesh: %d triangles',size(t,1))); xlabel('x'); ylabel('y');
subplot(2,2,2);
trisurf(t,p(:,1),p(:,2),u,'EdgeColor','none'); view(2); axis equal tight;
colorbar; title('Finite element solution'); xlabel('x'); ylabel('y');
subplot(2,2,3);
patch('Faces',t,'Vertices',p,'FaceVertexCData',sqrt(eta2), ...
    'FaceColor','flat','EdgeColor','none'); axis equal tight; colorbar;
title('Element indicator eta_K'); xlabel('x'); ylabel('y');
subplot(2,2,4);
loglog(history.nodes,history.estimator,'o-','LineWidth',1.2); hold on;
labels={'Estimator'};
if all(isfinite(history.L2))
    loglog(history.nodes,history.L2,'s-','LineWidth',1.2); labels{end+1}='L2 error';
end
if all(isfinite(history.H1semi))
    loglog(history.nodes,history.H1semi,'^-','LineWidth',1.2); labels{end+1}='H1 seminorm error';
end
grid on; xlabel('Number of nodes'); ylabel('Error / estimator'); legend(labels,'Location','best');
title('Adaptive convergence');
end
