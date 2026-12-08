function cca_restricted_permcca_reference(input_path, output_path, reference_dir)
% Execute unmodified pinned PermCCA for exact, role-preserving cluster groups.
% For partial fits, Sel=H*E is a centered coordinate selector, NOT the answer Q.
% PermCCA removes the intercept from Z; centering E restores that projection
% inside its genuine Theil sqrtm/inv calculation. Q is checked independently.
addpath(reference_dir);
assert(strcmp(which('permcca'),fullfile(reference_dir,'permcca.m')));
input=load(input_path);
rng(1,'twister');
results=cell(size(input.fixtures));
for i=1:numel(input.fixtures)
    f=input.fixtures{i};
    n=size(f.X,1);h=eye(n)-ones(n)/n;
    if f.partial
        e=eye(n);e=e(:,double(f.selected(:)));
        selection=h*e;
        z=h*f.Z;
        rz=eye(n)-z*pinv(z);
        q=rz*selection*sqrtm(inv(selection'*rz*selection));
        assert(max(abs(q(:)-f.Q(:))) <= 1e-10);
        assert(norm(q'*ones(n,1)) <= 1e-10);
        assert(norm(q'*q-eye(size(q,2)),'fro') <= 1e-10);
        % Compare to the full intercept-inclusive design with an actual selector.
        d=[ones(n,1),f.Z];residual=eye(n)-d*pinv(d);
        qdirect=residual*e*sqrtm(inv(e'*residual*e));
        assert(norm(q-qdirect,'fro') <= 1e-10);
    else
        q=eye(n);selection=[];
    end
    evalc('[pfwer,rho,a,b]=permcca(f.Y,f.X,size(f.Pset,2),f.Z,[],selection,true,double(f.Pset));');
    assert(all(abs(rho(:)-f.rho(:))<=1e-10+1e-9*abs(f.rho(:))),f.name);
    assert(isequal(pfwer(:),f.pfwer(:)),[f.name ': PermCCA closed p mismatch']);
    % Independent MATLAB reconstruction of every tail uses returned coefficients,
    % full coefficient complements and QR/SVD; PermCCA itself is not edited.
    y=q'*(h*f.Y);x=q'*(h*f.X);
    u=y*[a null(a')];v=x*[b null(b')];
    k=numel(rho);statistics=zeros(size(f.Pset,2),k);
    for j=1:k
        for ip=1:size(f.Pset,2)
            [qu,~]=qr(q*u(double(f.Pset(:,ip)),j:end),0);
            [qv,~]=qr(q*v(:,j:end),0);
            r=svd(qu'*qv);
            statistics(ip,j)=-sum(log1p(-r.^2));
        end
    end
    assert(all(abs(statistics(:)-f.statistics(:))<=1e-10+1e-9*abs(f.statistics(:))), ...
        [f.name ': complete statistic mismatch']);
    tolerance=64*eps*max(statistics,statistics(1,:));
    count=sum(statistics>=statistics(1,:)-tolerance,1);
    raw=count/size(statistics,1);
    assert(isequal(count(:),f.count(:)),[f.name ': inclusive count mismatch']);
    assert(isequal(raw(:),f.p(:)));
    assert(isequal(cummax(raw(:)),f.pfwer(:)));
    [~,~,fit_rho]=canoncorr(q*y,q*x);
    assert(all(abs(fit_rho(:)-f.rho(:))<=1e-10+1e-9*abs(f.rho(:))));
    results{i}=struct('name',f.name,'arrangements',size(f.Pset,2), ...
        'rho',rho,'pfwer',pfwer,'count',count,'raw_p',raw, ...
        'max_statistic_error',max(abs(statistics(:)-f.statistics(:))), ...
        'passed',true);
    fprintf('PASS unmodified PermCCA + every exact tail: %s\n',f.name);
end
report=struct('version',version,'reference_path',which('permcca'), ...
    'commit','f08f686c3cf47742320a0707e03effca8b896ebf', ...
    'adapter','Sel=H*E centered coordinate selector; independent full Theil check', ...
    'results',{results});
fid=fopen(output_path,'w');assert(fid>=0);closer=onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(report));
end
