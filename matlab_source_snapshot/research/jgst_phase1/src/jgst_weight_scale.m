function s=jgst_weight_scale(A,b,w,fixedScale)
% One whitening and one column-variable transformation at the solver boundary.
if nargin<4,fixedScale=[];end
s=struct('ok',false,'failure','invalid_input','A',A,'b',b(:),'w',w(:), ...
 'Aw',[],'lw',[],'scale',[],'As',[],'N',[],'rhs',[],'rank',0, ...
 'singularValues',[],'conditionScaled',Inf,'conditionNormal',Inf);
if ~isa(A,'double')||~isreal(A)||ndims(A)~=2||size(A,2)~=4|| ...
 size(A,1)~=numel(b)||numel(w)~=numel(b)||any(~isfinite(A(:)))|| ...
 any(~isfinite(b(:)))||any(~isfinite(w(:)))||any(w(:)<=0),return,end
if size(A,1)<4,s.failure='insufficient_observations';return,end
s.Aw=bsxfun(@times,A,sqrt(w(:)));s.lw=b(:).*sqrt(w(:));
if any(~isfinite(s.Aw(:)))||any(~isfinite(s.lw)),s.failure='invalid_scaling';return,end
if isempty(fixedScale),s.scale=sqrt(sum(s.Aw.^2,1));else,s.scale=fixedScale(:)';end
if numel(s.scale)~=4||any(~isfinite(s.scale))||any(s.scale<=0)
 s.failure='invalid_scaling';return
end
s.As=bsxfun(@rdivide,s.Aw,s.scale);
if any(~isfinite(s.As(:))),s.failure='invalid_scaling';return,end
s.singularValues=svd(s.As);cut=max(size(s.As))*eps(max(s.singularValues));
s.rank=sum(s.singularValues>cut);s.N=s.As'*s.As;s.rhs=s.As'*s.lw;
s.conditionScaled=cond(s.As);s.conditionNormal=cond(s.N);
if s.rank<4,s.failure='rank_deficient';return,end
s.ok=true;s.failure='';
end
