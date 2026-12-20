% Loads fields_all.mat, removes small disconnected solid fragments from each structure, re-extracts the mesh, and overwrites the STL and solid_*.mat files only if the result is valid and single-component.

clear; clc;
F = load('fields_all.mat');
x = F.x; y = F.y; z = F.z; h = F.h;
names = {'P','G','GP','PG'};
phis = {F.phiP,F.phiG,F.phiGP,F.phiPG};
stl = {'gradP_TPMS.stl','gradG_TPMS.stl','GP_TPMS.stl','PG_TPMS.stl'};
for s = 1:4
    phi = phis{s};
    [lab,cnt] = solid_components(phi < 0);
    [~,iMax] = max(cnt);
    fprintf('\n%s: %d solid component(s)\n',names{s},numel(cnt));
    for c = setdiff(1:numel(cnt),iMax)
        idx = find(lab == c);
        [r,cx,p] = ind2sub(size(phi),idx);
        fprintf(' removed fragment: %d voxels (%.4f mm^3) near x=%.1f y=%.1f z=%.1f mm\n',numel(idx), numel(idx)*h^3, mean(x(cx)), mean(y(r)), mean(z(p)));
        phi(idx) = abs(phi(idx));
    end
    M = extract_solid_mesh(phi,x,y,z);
    old = load(['solid_' names{s} '.mat'],'M');
    M.dC = old.M.dC; M.refPorosity = old.M.refPorosity;
    M.removedFragments = numel(cnt) - 1;
    fprintf(' Vs = %.3f mm^3 (was %.3f), solid comps = %d, mesh shells = %d, valid = %d\n',M.Vs, old.M.Vs, M.nSolidComp, M.nMeshComp, M.valid);
    if M.valid && M.nSolidComp == 1 && M.nMeshComp == 1
        stlwrite(triangulation(M.fv.faces,M.fv.vertices),stl{s});
        save(['solid_' names{s} '.mat'],'M','-v7.3');
    else
        warning('%s is still not clean: files not overwritten.',names{s});
    end
end
