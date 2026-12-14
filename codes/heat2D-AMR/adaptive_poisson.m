function [mesh,u,history,eta2,info] = adaptive_poisson(mesh,data,opts)
%ADAPTIVE_POISSON SOLVE -> ESTIMATE -> MARK -> REFINE.
% Input mesh must have been prepared once with prepare_mesh.
if nargin<3, opts=struct(); end
defaults=struct('theta',0.5,'max_steps',16,'max_elements',30000, ...
    'tol_est',0,'relative_tol',0.08,'n_quad',19,'n_edge_quad',3,'verbose',true);
fields=fieldnames(defaults);
for j=1:numel(fields)
    f=fields{j}; if ~isfield(opts,f), opts.(f)=defaults.(f); end
end
assert(opts.theta>0 && opts.theta<=1,'Require 0 < theta <= 1.');
assert(opts.max_steps>=1 && opts.max_steps==round(opts.max_steps), ...
    'max_steps must be a positive integer.');
assert(opts.max_elements>=size(mesh.tri,1),'Initial mesh exceeds element cap.');
assert(opts.tol_est>=0 && opts.relative_tol>=0,'Tolerances must be nonnegative.');
assert(ismember(opts.n_quad,[3 6 19 37]), ...
    'Use a positive-weight quadrature rule for squared residuals.');
check_mesh(mesh);
history=struct('step',[],'nodes',[],'elements',[],'dofs',[],'estimator',[], ...
    'L2',[],'H1semi',[],'min_quality',[],'marked',[],'seconds',[]);
if opts.verbose
    fprintf(' step    nodes   elements     dofs       eta          L2       H1-semi\n');
end
for it=1:opts.max_steps
    clock=tic;
    [u,info]=solve_poisson_p1(mesh,data,opts.n_quad,opts.n_edge_quad);
    eta2=estimate_residual(mesh,u,data,opts.n_quad,opts.n_edge_quad);
    est=sqrt(sum(eta2));
    [l2,h1]=compute_errors(mesh,u,data,opts.n_quad);
    stats=check_mesh(mesh);
    history.step(it)=it; history.nodes(it)=stats.nnodes;
    history.elements(it)=stats.nelements; history.dofs(it)=info.nfree;
    history.estimator(it)=est; history.L2(it)=l2; history.H1semi(it)=h1;
    history.min_quality(it)=stats.min_quality; history.marked(it)=0;
    history.seconds(it)=toc(clock);
    if opts.verbose
        fprintf('%5d %8d %10d %8d  %10.3e  %10.3e  %10.3e\n', ...
            it,stats.nnodes,stats.nelements,info.nfree,est,l2,h1);
    end
    reason='';
    if est==0
        reason='Zero estimator';
    elseif opts.tol_est>0 && est<=opts.tol_est
        reason='Absolute estimator tolerance';
    elseif opts.relative_tol>0 && est<=opts.relative_tol*history.estimator(1)
        reason='Relative estimator tolerance';
    elseif it==opts.max_steps
        reason='Maximum number of solves';
    elseif stats.nelements>=opts.max_elements
        reason='Element cap';
    end
    if ~isempty(reason), break; end
    marked=mark_dorfler(eta2,opts.theta);
    candidate=refine_marked(mesh,marked);
    if size(candidate.tri,1)>opts.max_elements
        reason='Next refinement would exceed element cap'; break;
    end
    history.marked(it)=numel(marked);
    check_mesh(candidate);
    mesh=candidate;
end
info.stop_reason=reason;
if opts.verbose, fprintf('Stopped: %s.\n',reason); end
% mesh,u,eta2 always refer to the SAME last SOLVED mesh.
end
