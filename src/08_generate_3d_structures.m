% Extrudes the optimized 2D fields over a 60x60x4 mm grid, builds the implicit fields of gradient P, gradient G, G-P and P-G with spatially varying C, extracts and validates each solid mesh, and writes the STL files and solid_*.mat and fields_all.mat.

clear; clc; close all;
h = 0.2; Lx = 60; Ly = 60; Lz = 4; a = 2;
deltaC = struct('P',0,'G',0,'PG',0,'GP',0);
x = (0:round(Lx/h))*h; y = (0:round(Ly/h))*h; z = (0:round(Lz/h))*h;
[X,Y,Z] = meshgrid(x,y,z);
nz = numel(z);
B = load('blend_stage1.mat');
Fd = griddedInterpolant({B.xf,B.yf},B.d, 'linear','linear');
Fp = griddedInterpolant({B.xf,B.yf},B.Pf,'linear','nearest');
d2 = Fd({x,y});
P2 = min(max(Fp({x,y}),0.25),0.75);
t2 = min(max((d2 - B.d_in)/(B.d_out - B.d_in),0),1);
al2 = alpha_beta_growth(t2,B.te);
ext = @(A2) repmat(A2.',1,1,nz);
al3 = ext(al2);
CP3 = ext((50.003 - 100*P2)/28.731);
CG3 = ext((50.031 - 100*P2)/32.811);
refPorosity = 100*mean(P2(:));
k = 2*pi/a;
fP = cos(k*X) + cos(k*Y) + cos(k*Z);
fG = sin(k*X).*cos(k*Y) + sin(k*Z).*cos(k*X) + sin(k*Y).*cos(k*Z);
phiP = fP - CP3;
phiG = fG - CG3;
phiPG = al3.*phiG + (1-al3).*phiP;
phiGP = al3.*phiP + (1-al3).*phiG;
if isfile('hybrid_stage2.mat')
    H = load('hybrid_stage2.mat');
    if isequal(size(H.phiHybrid),size(phiPG))
        sH = H.phiHybrid < 0;
        fprintf('Solid-voxel mismatch vs hybrid_stage2: rebuilt P-G %.2f %%, rebuilt G-P %.2f %%\n', ...
        100*mean(sH(:) ~= (phiPG(:)<0)), 100*mean(sH(:) ~= (phiGP(:)<0)));
        fprintf('The smaller value is your existing hybrid. If it is G-P, swap the PG/GP lines above.\n');
    else
        fprintf('hybrid_stage2 has a different size: consistency check skipped.\n');
    end
end
names = {'P','G','PG','GP'};
phis = {phiP,phiG,phiPG,phiGP};
stl = {'gradP_TPMS.stl','gradG_TPMS.stl','PG_TPMS.stl','GP_TPMS.stl'};
for s = 1:4
    name = names{s};
    fprintf('\n=== %s ===\n',name);
    M = extract_solid_mesh(phis{s} - deltaC.(name),x,y,z);
    M.dC = deltaC.(name);
    M.refPorosity = refPorosity;
    fprintf('Vs = %.3f mm^3, porosity = %.3f %%, dims %.3f x %.3f x %.3f mm, valid = %d\n', ...
    M.Vs, M.porosity, M.dims, M.valid);
    if M.valid
        stlwrite(triangulation(M.fv.faces,M.fv.vertices),stl{s});
    else
        warning('%s failed validation: STL not written.',name);
    end
    save(['solid_' name '.mat'],'M','-v7.3');
end
save('fields_all.mat','phiP','phiG','phiGP','phiPG','x','y','z','h','a','-v7.3');
function al = alpha_beta_growth(t,te)
    al = (1 + (te-t)/(te-0.5)) .* (t/te).^(te/(te-0.5));
end
