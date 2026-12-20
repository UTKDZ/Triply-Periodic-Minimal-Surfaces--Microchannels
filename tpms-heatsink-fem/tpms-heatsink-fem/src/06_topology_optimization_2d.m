% Runs the 2D thermal topology optimization: gradient check of the sensitivities, then Helmholtz filter, Heaviside projection and MMA updates with a mean-porosity constraint, followed by extra iterations at beta = 4. Plots the optimized porosity with the 48% contour and saves topopt_result.mat. Requires mmasub.m and subsolv.m on the path.

clear; clc; close all;
L = 60;
patch = 2;
q = 1;
ks = 1;
nside = 60;
Rfilt = 4;
eta = 0.5;
betaMax = 4;
betaEvery = 50;
vfrac = 0.5;
thmin = 0.25;
thmax = 0.75;
move = 0.1;
tol = 1e-3;
maxIter = 300;
rng(1);
probS = setup_problem(20,L,patch,q,ks,Rfilt,eta,vfrac,thmin,thmax);
thC = 0.5 + 0.3*(rand(probS.nel,1)-0.5);
[~,dc0,~,dV0] = evaluate(probS,thC,2);
hfd = 1e-6;
fprintf('Gradient check (analytic vs central difference):\n');
for i = randperm(probS.nel,5)
    tp = thC; tp(i) = tp(i)+hfd;
    tm = thC; tm(i) = tm(i)-hfd;
    [cp,~,Vp] = evaluate(probS,tp,2);
    [cm,~,Vm] = evaluate(probS,tm,2);
    dcFD = (cp-cm)/(2*hfd); dVFD = (Vp-Vm)/(2*hfd);
    fprintf(' elem %3d dc: %.6e vs %.6e (rel %.1e) | dV: %.6e vs %.6e (rel %.1e)\n', ...
    i, dc0(i), dcFD, abs(dc0(i)-dcFD)/abs(dcFD), dV0(i), dVFD, abs(dV0(i)-dVFD)/abs(dVFD));
end
fprintf('(relative errors should be ~1e-6 or smaller)\n\n');
prob = setup_problem(nside,L,patch,q,ks,Rfilt,eta,vfrac,thmin,thmax);
Vmax = vfrac*L^2;
thC = vfrac*ones(prob.nel,1);
beta = 1;
cHist = zeros(maxIter,1);
mMMA = 1; nMMA = prob.nel;
a0 = 1; aMMA = zeros(mMMA,1); cMMA = 1000*ones(mMMA,1); dMMA = zeros(mMMA,1);
xold1 = thC; xold2 = thC;
low = zeros(nMMA,1); upp = ones(nMMA,1);
mmaIter = 1;
c0 = [];
for it = 1:maxIter
    [c,dc,V,dV,out] = evaluate(prob,thC,beta);
    cHist(it) = c;
    if isempty(c0), c0 = c; end
    f0val = c/c0; df0dx = dc/c0;
    fval = V/Vmax - 1; dfdx = (dV/Vmax).';
    xmin = max(thC-move,0); xmax = min(thC+move,1);
    [thNew,~,~,~,~,~,~,~,~,low,upp] = mmasub(mMMA,nMMA,mmaIter,thC,xmin,xmax,xold1,xold2,f0val,df0dx,fval,dfdx,low,upp,a0,aMMA,cMMA,dMMA);
    xold2 = xold1; xold1 = thC;
    mmaIter = mmaIter + 1;
    change = max(abs(thNew-thC));
    thC = thNew;
    if mod(it,10)==1 || change < tol
        fprintf('it %3d c = %.5e mean porosity = %.2f %% beta = %g change = %.2e\n', ...
        it, c, 100*(1-V/L^2), beta, change);
    end
    betaChanged = false;
    if change < tol
        if beta >= betaMax, break; else, beta = min(2*beta,betaMax); betaChanged = true; end
    elseif mod(it,betaEvery)==0 && beta < betaMax
        beta = min(2*beta,betaMax); betaChanged = true;
    end
    if betaChanged
        xold1 = thC; xold2 = thC; low = zeros(nMMA,1); upp = ones(nMMA,1); mmaIter = 1;
    end
end
cHist = cHist(1:it);
nExtra = 200;
betaFix = 4;
histC = zeros(nExtra,1);
histG = zeros(nExtra,1);
histChg = zeros(nExtra,1);
xold1 = thC; xold2 = thC; low = zeros(nMMA,1); upp = ones(nMMA,1);
mmaIter = 1;
for kk = 1:nExtra
    [c,dc,V,dV] = evaluate(prob,thC,betaFix);
    f0val = c/c0; df0dx = dc/c0;
    fval = V/Vmax - 1; dfdx = (dV/Vmax).';
    xmin = max(thC-move,0); xmax = min(thC+move,1);
    [thNew,~,~,~,~,~,~,~,~,low,upp] = mmasub(mMMA,nMMA,mmaIter,thC,xmin,xmax, ...
    xold1,xold2,f0val,df0dx,fval,dfdx,low,upp,a0,aMMA,cMMA,dMMA);
    xold2 = xold1; xold1 = thC; mmaIter = mmaIter + 1;
    histC(kk) = c;
    histG(kk) = fval;
    histChg(kk) = max(abs(thNew-thC));
    thC = thNew;
    if mod(kk,10)==0
        fprintf('extra %3d c/c0 = %.6f g = %+.2e change = %.2e\n', ...
        kk, c/c0, fval, histChg(kk));
    end
end
[cF,~,VF] = evaluate(prob,thC,betaFix);
gF = VF/Vmax - 1;
fprintf('\n--- Results after %d extra iterations at beta = %g ---\n', nExtra, betaFix);
fprintf('Final compliance c = %.6e (c/c0 = %.5f)\n', cF, cF/c0);
fprintf('Volume constraint g = %+.3e (mean porosity %.3f %%)\n', gF, 100*(1-VF/L^2));
fprintf('Last design change change = %.3e (tolerance %.0e)\n', histChg(end), tol);
fprintf('Compliance drift over last 10 its: %.2e (relative)\n', ...
abs(histC(end)-histC(end-9))/histC(end));
figure;
subplot(3,1,1); plot(histC/c0,'LineWidth',1.3); grid on; ylabel('c / c_0');
subplot(3,1,2); plot(histG,'LineWidth',1.3); grid on; ylabel('g = V/V_{max}-1');
subplot(3,1,3); semilogy(histChg,'LineWidth',1.3); grid on; ylabel('design change');
xlabel('Extra iteration');
beta = betaFix;
cHist = [cHist; histC];
[c,~,V,~,out] = evaluate(prob,thC,beta);
Pfield = reshape(out.P,prob.nelx,prob.nely);
h = prob.h;
xc = ((1:prob.nelx)-0.5)*h; yc = ((1:prob.nely)-0.5)*h;
fprintf('\nFinal: c = %.5e (%.1f %% of initial), mean porosity %.2f %%\n', ...
c, 100*c/cHist(1), 100*mean(Pfield(:)));
fprintf('Porosity range: %.1f - %.1f %%; area with P < 48 %%: %.1f %%\n', ...
100*min(Pfield(:)), 100*max(Pfield(:)), 100*mean(Pfield(:)<0.48));
figure;
imagesc(xc,yc,100*Pfield.'); set(gca,'YDir','normal');
axis equal tight; colorbar; hold on;
contour(xc,yc,Pfield.',[0.48 0.48],'k','LineWidth',1.5);
plot(prob.x(prob.fixed),prob.y(prob.fixed),'ws','MarkerSize',3,'MarkerFaceColor','w');
xlabel('x (mm)'); ylabel('y (mm)');
title('Optimized porosity (%) with 48 % contour');
figure; plot(cHist/cHist(1),'LineWidth',1.5); grid on;
xlabel('Iteration'); ylabel('c / c_0'); title('Compliance history');
save('topopt_result.mat','Pfield','xc','yc','L','h','Rfilt','betaMax');
function prob = setup_problem(n,L,patch,q,ks,Rfilt,eta,vfrac,thmin,thmax)
    h = L/n; nel = n*n; nnode = (n+1)^2;
    [xn,yn] = ndgrid(linspace(0,L,n+1),linspace(0,L,n+1));
    x = xn(:); y = yn(:);
    nodeID = reshape(1:nnode,n+1,n+1);
    n1 = nodeID(1:n, 1:n ); n2 = nodeID(2:n+1,1:n );
    n3 = nodeID(2:n+1,2:n+1); n4 = nodeID(1:n, 2:n+1);
    elementNodes = [n1(:) n2(:) n3(:) n4(:)];
    [KE0,Fe0,ME0] = quad4_unit(h);
    iK = reshape(repmat(elementNodes,1,4).',16*nel,1);
    jK = reshape(repelem(elementNodes,1,4).',16*nel,1);
    F = accumarray(elementNodes(:),repelem(q*Fe0,nel),[nnode 1]);
    tol = 1e-9*L;
    onB = abs(y)<tol; onT = abs(y-L)<tol; onL = abs(x)<tol; onR = abs(x-L)<tol;
    nearX = (x<=patch+tol) | (x>=L-patch-tol);
    nearY = (y<=patch+tol) | (y>=L-patch-tol);
    fixed = find(((onB|onT)&nearX) | ((onL|onR)&nearY));
    free = setdiff((1:nnode)',fixed);
    r = Rfilt/(2*sqrt(3));
    sS = reshape((r^2*KE0(:)+ME0(:))*ones(1,nel),16*nel,1);
    S = sparse(iK,jK,sS,nnode,nnode);
    cols = repmat((1:nel)',4,1);
    Bm = sparse(elementNodes(:),cols,repelem(Fe0,nel),nnode,nel);
    Am = sparse(cols,elementNodes(:),0.25,nel,nnode);
    prob = struct('nelx',n,'nely',n,'nel',nel,'nnode',nnode,'h',h,'nu',h^2, ...
    'x',x,'y',y,'elementNodes',{elementNodes},'KE0',KE0,'iK',iK,'jK',jK, ...
    'F',F,'fixed',fixed,'free',free,'ks',ks,'eta',eta, ...
    'thmin',thmin,'thmax',thmax,'vfrac',vfrac, ...
    'dS',decomposition(S,'chol'),'B',Bm,'A',Am);
end
function [c,dc,V,dV,out] = evaluate(prob,thC,beta)
    [thF,thT,dTdF] = design_map(prob,thC,beta);
    span = prob.thmax - prob.thmin;
    thPhys = prob.thmin + span*thT;
    P = 1 - thPhys;
    [kn,dkdP] = tpms_k(P);
    elementK = prob.ks*kn;
    sK = reshape(prob.KE0(:)*elementK(:).',16*prob.nel,1);
    K = sparse(prob.iK,prob.jK,sK,prob.nnode,prob.nnode);
    Kff = K(prob.free,prob.free); Kff = (Kff+Kff.')/2;
    T = zeros(prob.nnode,1);
    T(prob.free) = Kff \ prob.F(prob.free);
    c = prob.F.'*T;
    Te = T(prob.elementNodes);
    ce = sum((Te*prob.KE0).*Te,2);
    dc_dthPhys = prob.ks*dkdP.*ce;
    dthPhys_dthF = span*dTdF;
    dc = filter_T(prob, dc_dthPhys.*dthPhys_dthF);
    V = sum(prob.nu*thPhys);
    dV = filter_T(prob, prob.nu*dthPhys_dthF);
    out = struct('P',P,'thPhys',thPhys,'T',T);
end
function [thF,thT,dTdF] = design_map(prob,thC,beta)
    thF = prob.A*(prob.dS\(prob.B*thC));
    den = tanh(beta*prob.eta) + tanh(beta*(1-prob.eta));
    thT = (tanh(beta*prob.eta) + tanh(beta*(thF-prob.eta)))/den;
    dTdF = beta*(1-tanh(beta*(thF-prob.eta)).^2)/den;
end
function g = filter_T(prob,gE)
    g = prob.B.'*(prob.dS\(prob.A.'*gE));
end
function [KE,Fe,ME] = quad4_unit(h)
    Xe = h*[0 0; 1 0; 1 1; 0 1];
    signs = [-1 -1; 1 -1; 1 1; -1 1];
    gp = [-1 1]/sqrt(3);
    KE = zeros(4); Fe = zeros(4,1); ME = zeros(4);
    for a = 1:2
        for b = 1:2
            xi = gp(a); eta = gp(b);
            N = (1+signs(:,1)*xi).*(1+signs(:,2)*eta)/4;
            dN = [signs(:,1).*(1+signs(:,2)*eta), signs(:,2).*(1+signs(:,1)*xi)]/4;
            J = Xe.'*dN; dJ = det(J);
            B = (dN/J).';
            KE = KE + (B.'*B)*dJ;
            Fe = Fe + N*dJ;
            ME = ME + (N*N.')*dJ;
        end
    end
end
function [k,dk] = tpms_k(P)
    kP = 1.813*exp(-0.995*P) - 0.7707; kG = 1.377*exp(-1.352*P) - 0.3681;
    dkP = -0.995*1.813*exp(-0.995*P); dkG = -1.352*1.377*exp(-1.352*P);
    isP = kP >= kG;
    k = max(kP,kG);
    dk = dkP.*isP + dkG.*(~isP);
end
