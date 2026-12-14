function out = compare_methods(A, l, opts)
% Input MUST be the original physical-unit matrix, never pre-scaled.
% Tikhonov minimizes ||As*z-l||^2 + alpha^2*||z||^2.
% This normalized-coordinate penalty is explicit and must be justified
% before adopting it as the dissertation's final regularization model.
if nargin < 3, opts = struct(); end
if ~isfield(opts,'tolerance'), opts.tolerance = 1e-10; end
if ~isfield(opts,'maxIterations'), opts.maxIterations = 5000; end
if ~isfield(opts,'repeats'), opts.repeats = 7; end
if ~isfield(opts,'alphas'), opts.alphas = logspace(-10,2,121); end
validateattributes(A,{'double'},{'2d','real','nonempty'});
l = l(:);
assert(size(A,1)==numel(l),'Observation count mismatch.');
assert(size(A,2)>=3,'Three position columns are required.');
assert(size(A,1)>=size(A,2),'This pilot requires an overdetermined system.');
assert(opts.repeats>=1 && opts.tolerance>0 && opts.maxIterations>=1);
assert(all(opts.alphas>0 & isfinite(opts.alphas)));
valid = all(isfinite(A),2) & isfinite(l) & any(A~=0,2);
out.inputRows = size(A,1); out.rejectedRows = sum(~valid);
A = A(valid,:); l = l(valid);
assert(~isempty(A),'No valid observations.');
assert(size(A,1)>=size(A,2),'Too few valid observation rows.');
scale = sqrt(sum(A.^2,1));
assert(all(scale>0),'Unobserved parameter: zero column.');
As = A./scale;
[U,S,V] = svd(As,'econ'); s = diag(S);
cutoff = max(size(As))*eps(max(s));
keep = s > cutoff;
opts.fullRank = sum(keep)==size(A,2);
out.rank = sum(keep); out.parameterCount = size(A,2);
out.conditionUnscaled = cond(A); out.conditionScaled = cond(As);
out.conditionNormalUnscaled = cond(A'*A);
out.conditionNormalScaled = cond(As'*As);
out.singularValuesScaled = s; out.svdCutoff = cutoff;
out.scale = scale; out.acceptedRows = size(A,1);
N = As'*As; b = As'*l;
out.methods = {'Jacobi','Gauss-Seidel','PCG','SVD','Tikhonov-GCV'};
out.solutions = nan(size(A,2),5);
out.timingSeconds = nan(opts.repeats,5);
out.info = cell(1,5);
% Warm each implementation once; timing includes scaling/factorization for
% every method and parameter selection for Tikhonov. Input filtering excluded.
for j=1:5
    [~,~] = dispatch(j,A,l,opts);
end
for rep=1:opts.repeats
    % Rotate execution order to reduce systematic order bias.
    order = circshift(1:5,[0,mod(rep-1,5)]);
    for j=order
        started = tic;
        [x,info] = dispatch(j,A,l,opts);
        out.timingSeconds(rep,j) = toc(started);
        out.solutions(:,j) = x; out.info{j}=info;
    end
end
out.medianSeconds = median(out.timingSeconds,1);
out.residualRMS = sqrt(mean((A*out.solutions-l).^2,1));
out.distanceToSVD = sqrt(sum((out.solutions-out.solutions(:,4)).^2,1));
% distanceToSVD mixes parameter units; use coordinateDistanceToSVD for metres.
out.coordinateDistanceToSVD = sqrt(sum((out.solutions(1:3,:)-out.solutions(1:3,4)).^2,1));
out.options = opts;
if out.rank==size(A,2)
    J = eye(size(N))-N./diag(N);
    G = -(tril(N)\triu(N,1));
    out.jacobiSpectralRadius = max(abs(eig(J)));
    out.gaussSeidelSpectralRadius = max(abs(eig(G)));
else
    out.jacobiSpectralRadius = NaN; out.gaussSeidelSpectralRadius = NaN;
end
end

function [x, info] = dispatch(j,A,l,opts)
scale = sqrt(sum(A.^2,1)); As = A./scale;
N = As'*As; b = As'*l;
info = struct('converged',true,'iterations',NaN);
switch j
    case {1,2,3}
        if ~opts.fullRank
            x=nan(size(As,2),1);
            info.converged=false; info.reason='Rank deficient: ordinary normal-system solver skipped.';
            return;
        end
        if j<=2
            names={'Jacobi','Gauss-Seidel'};
            [z,info]=solve_stationary(N,b,names{j},opts.tolerance,opts.maxIterations);
        else
            M=zeros(size(N)); M(1:3,1:3)=N(1:3,1:3);
            if size(N,1)>3, M(4:end,4:end)=diag(diag(N(4:end,4:end))); end
            [z,flag,relres,it,resvec]=pcg(N,b,opts.tolerance,opts.maxIterations,M);
            info.flag=flag; info.converged=flag==0;
            info.relativeResidual=relres; info.iterations=it;
            info.history=resvec/max(norm(b),realmin);
            info.preconditioner='3D position block plus diagonal nuisance parameters';
        end
    case 4
        [U,S,V]=svd(As,'econ'); s=diag(S);
        cutoff=max(size(As))*eps(max(s)); keep=s>cutoff;
        z=V(:,keep)*((U(:,keep)'*l)./s(keep));
        info.cutoff=cutoff; info.rank=sum(keep);
    case 5
        [U,S,V]=svd(As,'econ'); s=diag(S); y=U'*l;
        orthogonalResidual=norm(l-U*y)^2;
        scores=nan(size(opts.alphas));
        for k=1:numel(opts.alphas)
            f=s.^2./(s.^2+opts.alphas(k)^2);
            rss=orthogonalResidual+sum(((1-f).*y).^2);
            scores(k)=rss/(size(As,1)-sum(f))^2;
        end
        [~,k]=min(scores); alpha=opts.alphas(k);
        z=V*((s./(s.^2+alpha^2)).*y);
        info.alpha=alpha; info.gcv=scores; info.alphas=opts.alphas;
        info.gridBoundary=k==1 || k==numel(opts.alphas);
        info.penalty='alpha^2 times squared norm of normalized parameter vector';
end
x=z./scale';
end
