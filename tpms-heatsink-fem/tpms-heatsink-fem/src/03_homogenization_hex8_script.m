% Standalone periodic homogenization of a P-type TPMS unit cell on a 30x30x30 Hex8 mesh: assembles the periodic conductivity matrix, solves the three unit-gradient fluctuation fields and prints the effective conductivity tensor with symmetry and cubic checks.

clear; clc;
Lx = 10; Ly = 10; Lz = 10;
nx = 30; ny = 30; nz = 30;
if nx ~= ny || ny ~= nz, error('Cubic mesh assumed.'); end
dx = Lx/nx; dy = Ly/ny; dz = Lz/nz;
nnode = (nx+1)*(ny+1)*(nz+1);
nel = nx*ny*nz;
C = 0.069716;
xv = ((1:nx)-0.5)/nx;
[X,Y,Z] = ndgrid(xv,xv,xv);
phi = cos(2*pi*X) + cos(2*pi*Y) + cos(2*pi*Z) - C;
solidElement = phi(:) <= 0;
nodeID = reshape(1:nnode,nx+1,ny+1,nz+1);
elementNodes = zeros(nel,8);
voidElement = ~solidElement;
e = 0;
for iz = 1:nz
    for iy = 1:ny
        for ix = 1:nx
            e = e + 1;
            n1 = nodeID(ix, iy, iz);
            n2 = nodeID(ix+1,iy, iz);
            n3 = nodeID(ix+1,iy+1,iz);
            n4 = nodeID(ix, iy+1,iz);
            n5 = nodeID(ix, iy, iz+1);
            n6 = nodeID(ix+1,iy, iz+1);
            n7 = nodeID(ix+1,iy+1,iz+1);
            n8 = nodeID(ix, iy+1,iz+1);
            elementNodes(e,:) =[n1 n2 n3 n4 n5 n6 n7 n8];
        end
    end
end
[xn,yn,zn] = ndgrid(linspace(0,Lx,nx+1),linspace(0,Ly,ny+1), linspace(0,Lz,nz+1));
gcoord = [xn(:),yn(:),zn(:)];
kSolid = 0.112;
kVoid = 1e-6*kSolid;
elementK = kVoid*ones(nel,1);
elementK(solidElement) = kSolid;
N = nx;
if nx ~= ny || ny ~= nz
    error('This implementation assumes a cubic mesh.');
end
periodicID = reshape(1:N^3,N,N,N);
periodicMap = zeros(nnode,1);
for iz = 0:N
    for iy = 0:N
        for ix = 0:N
            originalNode = nodeID(ix+1,iy+1,iz+1);
            periodicNode = periodicID(mod(ix,N)+1,mod(iy,N)+1,mod(iz,N)+1);
            periodicMap(originalNode) = periodicNode;
        end
    end
end
nPeriodic = N^3;
periodicElements = periodicMap(elementNodes);
gp = [-1 1]/sqrt(3);
nodeSigns = [
-1 -1 -1
1 -1 -1
1 1 -1
-1 1 -1
-1 -1 1
1 -1 1
1 1 1
-1 1 1
];
[Ke0,Bgp,detJ] = hex8_periodic(gcoord(elementNodes(1,:),:),nodeSigns,gp);
iK = zeros(64*nel,1);
jK = zeros(64*nel,1);
for e = 1:nel
    enodes = periodicElements(e,:);
    [ii,jj] = ndgrid(enodes,enodes);
    range = (e-1)*64+(1:64);
    iK(range) = ii(:);
    jK(range) = jj(:);
end
sK = kron(elementK(:),Ke0(:));
Kperiodic = sparse(iK,jK,sK,nPeriodic,nPeriodic);
G = eye(3);
F = zeros(nPeriodic,3);
for e = 1:nel
    enodes = periodicElements(e,:);
    ke = elementK(e);
    Fe = zeros(8,3);
    for ig = 1:2
        for jg = 1:2
            for kg = 1:2
                B = Bgp{ig,jg,kg};
                weight = detJ(ig,jg,kg);
                Fe = Fe + B'*ke*G*weight;
            end
        end
    end
    for a = 1:8
        F(enodes(a),:) = F(enodes(a),:) + Fe(a,:);
    end
end
fixedPeriodic = 1;
freePeriodic = setdiff(1:nPeriodic,fixedPeriodic);
Kff = Kperiodic(freePeriodic,freePeriodic);
W = zeros(nPeriodic,3);
for j = 1:3
    W(freePeriodic,j) = Kff\(-F(freePeriodic,j));
end
V = Lx*Ly*Lz;
Qaverage = zeros(3,3);
for e = 1:nel
    enodes = periodicElements(e,:);
    ke = elementK(e);
    We = W(enodes,:);
    for ig = 1:2
        for jg = 1:2
            for kg = 1:2
                B = Bgp{ig,jg,kg};
                gradW = B*We;
                localGradient = G + gradW;
                q = -ke*localGradient;
                Qaverage = Qaverage + q*detJ(ig,jg,kg);
            end
        end
    end
end
Qaverage = Qaverage/V;
kEffective = -Qaverage;
kNormalized = kEffective/kSolid;
fprintf('\nPERIODIC HOMOGENIZATION RESULTS\n');
fprintf('Periodic DOFs: %d\n',nPeriodic);
fprintf('\nEffective conductivity tensor:\n');
disp(kEffective);
fprintf('Normalized conductivity tensor:\n');
disp(kNormalized);
fprintf('Diagonal terms:\n');
fprintf('k11 = %.6f\n',kNormalized(1,1));
fprintf('k22 = %.6f\n',kNormalized(2,2));
fprintf('k33 = %.6f\n',kNormalized(3,3));
fprintf('\nOff-diagonal terms:\n');
fprintf('k12 = %.6e\n',kNormalized(1,2));
fprintf('k13 = %.6e\n',kNormalized(1,3));
fprintf('k21 = %.6e\n',kNormalized(2,1));
fprintf('k23 = %.6e\n',kNormalized(2,3));
fprintf('k31 = %.6e\n',kNormalized(3,1));
fprintf('k32 = %.6e\n',kNormalized(3,2));
tensorSymmetryError = norm(kNormalized-kNormalized','fro');
diagonalMean = mean(diag(kNormalized));
cubicError = max(abs(diag(kNormalized)-diagonalMean));
offDiagonalError = norm(kNormalized-diag(diag(kNormalized)),'fro');
fprintf('\nVALIDATION CHECKS\n');
fprintf('Tensor symmetry error: %.6e\n',tensorSymmetryError);
fprintf('Cubic diagonal deviation: %.6e\n',cubicError);
fprintf('Off-diagonal norm: %.6e\n', ...
offDiagonalError);
fprintf('Mean normalized conductivity: %.6f\n',diagonalMean);
function [Ke,Bgp,detJ] = hex8_periodic(Xe,signs,gp)
    Ke = zeros(8,8);
    Bgp = cell(2,2,2);
    detJ = zeros(2,2,2);
    for a = 1:2
        for b = 1:2
            for c = 1:2
                xi = gp(a);
                eta = gp(b);
                zeta = gp(c);
                dN = zeros(8,3);
                for m = 1:8
                    sx = signs(m,1);
                    sy = signs(m,2);
                    sz = signs(m,3);
                    dN(m,1) = sx*(1+sy*eta)*(1+sz*zeta)/8;
                    dN(m,2) = sy*(1+sx*xi)*(1+sz*zeta)/8;
                    dN(m,3) = sz*(1+sx*xi)*(1+sy*eta)/8;
                end
                J = Xe'*dN;
                detJ(a,b,c) = det(J);
                if detJ(a,b,c) <= 0
                    error('Non-positive Jacobian');
                end
                B = (dN/J)';
                Bgp{a,b,c} = B;
                Ke = Ke + B'*B*detJ(a,b,c);
            end
        end
    end
end
