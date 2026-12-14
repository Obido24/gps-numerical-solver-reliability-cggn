function [x, info] = solve_stationary(N, b, method, tol, maxIter)
% Relative normal-system residual stopping; always return the tested iterate.
x = zeros(size(b));
history = nan(maxIter+1,1);
denom = max(norm(b), realmin(class(b)));
history(1) = norm(b-N*x)/denom;
info.converged = history(1) <= tol;
info.iterations = 0;
if any(diag(N) <= 0) || any(~isfinite(N(:)))
    error('GNSS:InvalidNormalMatrix','Stationary solver requires positive finite diagonal.');
end
for k = 1:maxIter
    if info.converged, break; end
    switch method
        case 'Jacobi'
            x = (b-(N-diag(diag(N)))*x)./diag(N);
        case 'Gauss-Seidel'
            x = tril(N) \ (b-triu(N,1)*x);
        otherwise
            error('GNSS:UnknownMethod','Unknown stationary method.');
    end
    history(k+1) = norm(b-N*x)/denom;
    info.iterations = k;
    if ~isfinite(history(k+1)), break; end
    info.converged = history(k+1) <= tol;
end
info.relativeResidual = history(info.iterations+1);
info.history = history(1:info.iterations+1);
end
