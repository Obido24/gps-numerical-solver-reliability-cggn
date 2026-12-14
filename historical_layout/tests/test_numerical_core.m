function test_numerical_core()
root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'src'));
rng(14516);
A=randn(250,4); A(:,4)=A(:,4)*299792458;
truth=[1.2;-2.3;0.4;2e-7]; l=A*truth;
o=struct('repeats',1,'tolerance',1e-12,'maxIterations',5000);
r=compare_methods(A,l,o);
assert(max(abs(r.solutions(:,4)-truth))<1e-10,'Physical units not recovered.');
assert(norm(r.solutions(1:3,3)-truth(1:3))<1e-8,'PCG accuracy failure.');
assert(r.info{1}.converged && r.info{2}.converged,'Stationary convergence failure.');
for j=1:3
    assert(r.info{j}.relativeResidual<=o.tolerance,'Returned residual exceeds tolerance.');
end
r2=compare_methods([A;zeros(1,4);nan(1,4)],[l;123;NaN],o);
assert(r2.rejectedRows==2 && r2.acceptedRows==250,'Invalid row filtering failure.');
assert(norm(r2.solutions(:,4)-r.solutions(:,4))<1e-10);
B=randn(100,4);B(:,3)=B(:,2); lb=B*[1;2;3;4];
rr=compare_methods(B,lb,o);
assert(rr.rank==3 && all(isfinite(rr.solutions(:,4))),'Rank-aware SVD failure.');
assert(~rr.info{3}.converged,'Rank-deficient PCG must not report success.');
assert(norm(B*rr.solutions(:,4)-lb)<1e-10,'SVD residual failure.');
% Regression: the returned iterate must be the iterate used in the stop test.
[x,info]=solve_stationary(eye(4),ones(4,1),'Jacobi',1e-12,10);
assert(isequal(x,ones(4,1)) && info.iterations==1,'Stale iterate regression.');
fprintf('Numerical core tests passed.\n');
end
