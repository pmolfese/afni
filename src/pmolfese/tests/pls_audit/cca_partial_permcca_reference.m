function cca_partial_permcca_reference(input_path, output_path, reference_dir)
% Validate the unmodified pinned PermCCA with a synchronized residual basis.
% Sel=Q reconstructs Q, bypassing only its arbitrary basis/constant removal;
% it does not test restricted-exchangeability Theil inference.
addpath(reference_dir);
input = load(input_path);
results = cell(size(input.fixtures));
for i = 1:numel(input.fixtures)
    f = input.fixtures{i};
    z = double(f.Z); z = z - mean(z,1);
    rz = eye(size(z,1))-z*pinv(z);
    reconstructed = rz*f.Q*sqrtm(inv(f.Q'*rz*f.Q));
    assert(max(abs(reconstructed(:)-f.Q(:))) < 1e-10);
    assert(max(abs(f.Q'*ones(size(z,1),1))) < 1e-10);
    [pfwer,rho] = permcca(f.Y,f.X,size(f.Pset,2),f.Z,[],f.Q,true,f.Pset);
    % Independent direct residual fit includes intercept and the complete Z.
    design = [ones(size(z,1),1),z];
    residual = eye(size(z,1))-design*pinv(design);
    [~,~,matlab_rho] = canoncorr(residual*f.X,residual*f.Y);
    assert(all(abs(rho(:)-f.rho(:)) <= 1e-10+1e-9*abs(f.rho(:))));
    assert(all(abs(matlab_rho(:)-f.rho(:)) <= 1e-10+1e-9*abs(f.rho(:))));
    assert(isequal(pfwer(:),f.pfwer(:)));
    results{i} = struct('name',f.name,'rho',rho,'pfwer',pfwer,'passed',true);
end
report = struct('version',version,'commit','f08f686c3cf47742320a0707e03effca8b896ebf', ...
    'basis_adapter','matrix Sel=Q, intercept removed explicitly','results',{results});
fid=fopen(output_path,'w');assert(fid>=0);closer=onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(report));
end
