function marked = mark_dorfler(eta2, theta)
%MARK_DORFLER Smallest sorted bulk set: sum(eta2(marked)) >= theta*sum(eta2).
assert(isscalar(theta) && theta>0 && theta<=1,'Require 0 < theta <= 1.');
assert(all(isfinite(eta2(:)) & eta2(:)>=0),'Invalid squared indicators.');
if sum(eta2)==0, marked=zeros(0,1); return; end
[v,order]=sort(eta2(:),'descend');
n=find(cumsum(v)>=theta*sum(v),1,'first');
if isempty(n), n=numel(v); end  % protection against roundoff at theta=1
marked=order(1:n);
end
