% Sets up and verifies the 2D four-corner-sink thermal problem on a 60x60 mm plate with Q4 elements: tabulates the paper conductivity relations, checks the element matrix and energy balance, runs a mesh sensitivity test and plots the temperature field at uniform 50% porosity.

clear; clc; close all;
L = 60;
patch = 2;
q = 1;
ks = 1;
fprintf(' P%% C_P C_G kH_P kH_G envelope\n');
for Ppct = 25:5:75
    CP = C_from_porosity(Ppct,'P'); CG = C_from_porosity(Ppct,'G');
    [kenv,~] = tpms_k(Ppct/100);
    fprintf('%4d %7.4f %7.4f %7.4f %7.4f %7.4f\n', Ppct, CP, CG, kH_of_C(CP,'P'), kH_of_C(CG,'G'), kenv);
end
Pc = fzero(@(P) (1.813*exp(-0.995*P)-0.7707) - (1.377*exp(-1.352*P)-0.3681), 0.5);
fprintf('Crossover of the paper fits: %.2f %% porosity (paper quotes 48 %%)\n\n', 100*Pc);
KE_closed = [4 -1 -2 -1; -1 4 -1 -2; -2 -1 4 -1; -1 -2 -1 4]/6;
KE_test = quad4_unit(1);
fprintf('Q4 element matrix error vs closed form: %.2e\n\n', norm(KE_test-KE_closed,'fro'));
nelx = 60; nely = 60;
Puniform = 0.50;
[T,c,K,F,fixed,x,y] = thermal_solve(nelx,nely,L,patch,q,ks,Puniform);
R = K*T - F;
fprintf('--- Verification (uniform P = %.2f) ---\n', Puniform);
fprintf('Nodes %d, elements %d, fixed nodes %d\n', numel(T), nelx*nely, numel(fixed));
fprintf('Heat leaving through sinks: %.6f (applied q*L^2 = %.6f)\n', -sum(R(fixed)), q*L^2);
fprintf('K symmetry error: %.2e, max |row sum|: %.2e\n', ...
full(max(max(abs(K-K.')))), full(max(abs(sum(K,2)))));
Tm = reshape(T,nelx+1,nely+1);
fprintf('Symmetry errors (x-mirror, y-mirror, x<->y): %.2e %.2e %.2e\n',max(abs(Tm(:)-reshape(flipud(Tm),[],1))),max(abs(Tm(:)-reshape(fliplr(Tm),[],1))),max(abs(Tm(:)-reshape(Tm.',[],1))));
fprintf('Compliance c = F''T = %.6e, max T = %.6e\n\n', c, max(T));
for n = [30 60 120]
    [Tn,cn] = thermal_solve(n,n,L,patch,q,ks,Puniform);
    fprintf('mesh %3dx%-3d c = %.6e max T = %.6e\n', n, n, cn, max(Tn));
end
figure;
imagesc(unique(x),unique(y),Tm.'); set(gca,'YDir','normal');
axis equal tight; colorbar; hold on;
plot(x(fixed),y(fixed),'rs','MarkerSize',4,'MarkerFaceColor','r');
xlabel('x (mm)'); ylabel('y (mm)');
title('Normalized temperature, uniform porosity');
function [T,c,K,F,fixed,x,y] = thermal_solve(nelx,nely,L,patch,q,ks,Pfield)
    if nelx ~= nely, error('Square mesh assumed.'); end
    h = L/nelx;
    nnode = (nelx+1)*(nely+1);
    nel = nelx*nely;
    [xn,yn] = ndgrid(linspace(0,L,nelx+1), linspace(0,L,nely+1));
    x = xn(:); y = yn(:);
    nodeID = reshape(1:nnode,nelx+1,nely+1);
    n1 = nodeID(1:nelx, 1:nely );
    n2 = nodeID(2:nelx+1, 1:nely );
    n3 = nodeID(2:nelx+1, 2:nely+1);
    n4 = nodeID(1:nelx, 2:nely+1);
    elementNodes = [n1(:) n2(:) n3(:) n4(:)];
    if isscalar(Pfield), Pfield = Pfield*ones(nelx,nely); end
    kn = tpms_k(Pfield(:));
    elementK = ks*kn;
    [KE0,Fe0] = quad4_unit(h);
    iK = reshape(repmat(elementNodes,1,4).',16*nel,1);
    jK = reshape(repelem(elementNodes,1,4).',16*nel,1);
    sK = reshape(KE0(:)*elementK(:).',16*nel,1);
    K = sparse(iK,jK,sK,nnode,nnode);
    F = accumarray(elementNodes(:), repelem(q*Fe0,nel), [nnode 1]);
    tol = 1e-9*L;
    onB = abs(y) < tol; onT = abs(y-L) < tol;
    onL = abs(x) < tol; onR = abs(x-L) < tol;
    nearX = (x <= patch+tol) | (x >= L-patch-tol);
    nearY = (y <= patch+tol) | (y >= L-patch-tol);
    fixed = find( ((onB|onT) & nearX) | ((onL|onR) & nearY) );
    free = setdiff((1:nnode)',fixed);
    Kff = K(free,free);
    Kff = (Kff+Kff.')/2;
    T = zeros(nnode,1);
    T(free) = Kff \ F(free);
    c = F.'*T;
end
function [KE,Fe] = quad4_unit(h)
    Xe = h*[0 0; 1 0; 1 1; 0 1];
    signs = [-1 -1; 1 -1; 1 1; -1 1];
    gp = [-1 1]/sqrt(3);
    KE = zeros(4,4); Fe = zeros(4,1);
    for a = 1:2
        for b = 1:2
            xi = gp(a); eta = gp(b);
            N = (1+signs(:,1)*xi).*(1+signs(:,2)*eta)/4;
            dN = [signs(:,1).*(1+signs(:,2)*eta),signs(:,2).*(1+signs(:,1)*xi )]/4;
            J = Xe.'*dN;
            dJ = det(J);
            B = (dN/J).';
            KE = KE + (B.'*B)*dJ;
            Fe = Fe + N*dJ;
        end
    end
end
function [k,dk,isP] = tpms_k(P)
    kP = 1.813*exp(-0.995*P) - 0.7707;
    kG = 1.377*exp(-1.352*P) - 0.3681;
    dkP = -0.995*1.813*exp(-0.995*P);
    dkG = -1.352*1.377*exp(-1.352*P);
    isP = kP >= kG;
    k = max(kP,kG);
    dk = dkP.*isP + dkG.*(~isP);
end
function Ppct = porosity_from_C(C,type)
    switch upper(type)
        case 'P', Ppct = -28.731*C + 50.003;
        case 'G', Ppct = -32.811*C + 50.031;
        otherwise, error('type must be ''P'' or ''G''');
    end
end
function C = C_from_porosity(Ppct,type)
    switch upper(type)
        case 'P', C = (50.003 - Ppct)/28.731;
        case 'G', C = (50.031 - Ppct)/32.811;
        otherwise, error('type must be ''P'' or ''G''');
    end
end
function k = kH_of_C(C,type)
    P = porosity_from_C(C,type)/100;
    switch upper(type)
        case 'P', k = 1.813*exp(-0.995*P) - 0.7707;
        case 'G', k = 1.377*exp(-1.352*P) - 0.3681;
        otherwise, error('type must be ''P'' or ''G''');
    end
end
