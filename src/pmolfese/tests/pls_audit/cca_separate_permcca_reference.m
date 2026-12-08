function cca_separate_permcca_reference(input_path, output_path, reference_dir)
% C1: native separate-nuisance roots and independent fits of every lifted tail.
% PermCCA accepts one Sel argument, so its native unequal-basis permutation
% loop cannot be synchronized with two explicit intercept-free bases. Calling
% the unmodified solver on each supplied tail tests its CCA/statistic algebra,
% not that native loop or the statistical validity of the candidate procedure.
addpath(reference_dir);
assert(strcmp(which('permcca'),fullfile(reference_dir,'permcca.m')));
input=load(input_path);results=cell(size(input.fixtures));
rng(1,'twister');
for i=1:numel(input.fixtures)
    f=input.fixtures{i};
    evalc('[~,rho]=permcca(f.X,f.Y,1,f.Zx,f.Zy,[],false);');
    assert(all(abs(rho(:)-f.rho(:))<=1e-10+1e-9*abs(f.rho(:))),f.name);
    x=f.Qx*f.U;y=f.Qy*f.V;k=numel(rho);
    [~,~,direct]=canoncorr(x(:,1:k),y(:,1:k));
    assert(all(abs(direct(:)-f.rho(:))<=1e-10+1e-9*abs(f.rho(:))),f.name);
    statistics=zeros(size(f.Pset,2),k);
    for ip=1:size(f.Pset,2)
        for j=1:k
            xx=f.Qx*f.U(double(f.Pset(:,ip)),j:end);
            yy=f.Qy*f.V(:,j:end);
            tail_roots=[];
            evalc('[~,tail_roots]=permcca(xx,yy,1);');
            statistics(ip,j)=-sum(log1p(-tail_roots.^2));
        end
    end
    assert(all(abs(statistics(:)-f.statistics(:))<=1e-10+1e-9*abs(f.statistics(:))),f.name);
    tolerance=64*eps*max(statistics,statistics(1,:));
    count=sum(statistics>=statistics(1,:)-tolerance,1);
    assert(isequal(count(:),double(f.count(:))),[f.name ': counts']);
    raw=count/size(statistics,1);
    assert(isequal(raw(:),f.p(:)));
    assert(isequal(cummax(raw(:)),f.pfwer(:)));
    results{i}=struct('name',f.name,'passed',true,'arrangements',size(f.Pset,2), ...
        'statistics',numel(statistics),'max_statistic_error',max(abs(statistics(:)-f.statistics(:))));
    fprintf('PASS native PermCCA fit and supplied tails: %s\n',f.name);
end
report=struct('version',version,'reference_path',which('permcca'), ...
    'commit','f08f686c3cf47742320a0707e03effca8b896ebf', ...
    'native_unequal_basis_permutation_loop_validated',false,'results',{results});
fid=fopen(output_path,'w');assert(fid>=0);closer=onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(report));
end
