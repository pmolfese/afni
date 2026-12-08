function cca_permcca_reference(fixture_file, output_file, reference_dir)
% Run unmodified pinned PermCCA and MATLAB canoncorr on saved AFNI permutations.
% Only full-rank retained coordinates are supplied; no nuisance inference here.
addpath(reference_dir);
data = load(fixture_file);
results = cell(size(data.fixtures));
rng(1, 'twister');
for i = 1:numel(data.fixtures)
    f = data.fixtures{i};
    % PermCCA permutes its FIRST argument. AFNI's mapping moves behavioral Y.
    evalc('[pfwer, r] = permcca(f.Y, f.X, size(f.Pset,2), [], [], [], true, double(f.Pset));');
    [~,~,r_builtin] = canoncorr(f.X, f.Y);
    assert(all(abs(r(:)-f.rho(:)) <= 1e-10+1e-9*abs(f.rho(:))), 'PermCCA correlations differ');
    assert(all(abs(r_builtin(:)-f.rho(:)) <= 1e-10+1e-9*abs(f.rho(:))), 'canoncorr correlations differ');
    assert(isequal(pfwer(:), f.pfwer(:)), 'PermCCA closed p-values differ');
    results{i} = struct('name',f.name,'rho',r,'pfwer',pfwer,'canoncorr_rho',r_builtin);
    fprintf('PASS unmodified PermCCA and canoncorr: %s\n',f.name);
end
report = struct('matlab_version',version,'reference_commit', ...
    'f08f686c3cf47742320a0707e03effca8b896ebf','results',{results});
fid = fopen(output_file,'w');
assert(fid ~= -1, 'Cannot create reference report');
closer = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', jsonencode(report));
end
