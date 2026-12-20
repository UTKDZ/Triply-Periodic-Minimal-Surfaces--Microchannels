% Function: periodic homogenization of a TPMS unit cell. Inputs: N elements per direction, level constant C and type P or G. Returns the normalized 3x3 effective conductivity tensor and the porosity in percent.

function [kNormalized, porosity] = periodic_TPMS(N,C,type)
    if nargin < 2
        error('Provide at least N and C. Example: periodic_TPMS(30,0.069716)');
    end
    if nargin < 3
        type = 'P';
    end
    if N < 2 || N ~= floor(N)
        error('N must be an integer >= 2.');
    end
    Lx = 10; Ly = 10; Lz = 10;
    nx = N;
    ny = N;
    nz = N;
    nnode = (nx+1)*(ny+1)*(nz+1);
    nel = nx*ny*nz;
    xv = ((1:nx)-0.5)/nx;
    [X,Y,Z] = ndgrid(xv,xv,xv);
    switch upper(type)
        case 'P'
            f = cos(2*pi*X) + cos(2*pi*Y) + cos(2*pi*Z);
        case 'G'
            f = sin(2*pi*X).*cos(2*pi*Y)+ sin(2*pi*Z).*cos(2*pi*X)+ sin(2*pi*Y).*cos(2*pi*Z);
        otherwise
            error('Unknown TPMS type. Use P or G.');
    end
    phi = f - C;
    solidElement = phi(:) <= 0;
    porosity = 100*(1 - nnz(solidElement)/nel);
    [xn,yn,zn] = ndgrid(linspace(0,Lx,nx+1),linspace(0,Ly,ny+1),linspace(0,Lz,nz+1));
    gcoord = [xn(:),yn(:),zn(:)];
    nodeID = reshape(1:nnode,nx+1,ny+1,nz+1);
    n1 = nodeID(1:nx, 1:ny, 1:nz);
    n2 = nodeID(2:nx+1, 1:ny, 1:nz);
    n3 = nodeID(2:nx+1, 2:ny+1, 1:nz);
    n4 = nodeID(1:nx, 2:ny+1, 1:nz);
    n5 = nodeID(1:nx, 1:ny, 2:nz+1);
    n6 = nodeID(2:nx+1, 1:ny, 2:nz+1);
    n7 = nodeID(2:nx+1, 2:ny+1, 2:nz+1);
    n8 = nodeID(1:nx, 2:ny+1, 2:nz+1);
    elementNodes = [n1(:) n2(:) n3(:) n4(:) n5(:) n6(:) n7(:) n8(:)];
    kSolid = 0.112;
    kVoid = 1e-6*kSolid;
    elementK = kVoid*ones(nel,1);
    elementK(solidElement) = kSolid;
    [ix,iy,iz] = ndgrid(0:N,0:N,0:N);
    periodicID = reshape(1:N^3,N,N,N);
    periodicMap = periodicID(sub2ind([N N N],mod(ix,N)+1,mod(iy,N)+1,mod(iz,N)+1));
    periodicMap = periodicMap(:);
    nPeriodic = N^3;
    periodicElements = periodicMap(elementNodes);
    gp = [-1 1]/sqrt(3);
    nodeSigns = [-1 -1 -1;
    1 -1 -1;
    1 1 -1;
    -1 1 -1;
    -1 -1 1;
    1 -1 1;
    1 1 1;
    -1 1 1];
    [Ke0,Bgp,detJ,Fe0] = hex8_periodic(gcoord(elementNodes(1,:),:),nodeSigns,gp);
    iK = reshape(repmat(periodicElements,1,8).',64*nel,1);
    jK = reshape(repelem(periodicElements,1,8).',64*nel,1);
    sK = kron(elementK,Ke0(:));
    Kperiodic = sparse(iK,jK,sK,nPeriodic,nPeriodic);
    F = zeros(nPeriodic,3);
    for a = 1:8
        for j = 1:3
            F(:,j) = F(:,j) + accumarray( periodicElements(:,a),elementK*Fe0(a,j),[nPeriodic 1]);
        end
    end
    freePeriodic = 2:nPeriodic;
    Kff = Kperiodic(freePeriodic,freePeriodic);
    Kff = (Kff + Kff.')/2;
    W = zeros(nPeriodic,3);
    W(freePeriodic,:) = Kff\(-F(freePeriodic,:));
    kEffective = zeros(3,3);
    for ig = 1:2
        for jg = 1:2
            for kg = 1:2
                B = Bgp{ig,jg,kg};
                dJ = detJ(ig,jg,kg);
                for j = 1:3
                    Wj = reshape(W(periodicElements(:),j),nel,8);
                    localGradient = Wj*B.';
                    localGradient(:,j) = localGradient(:,j) + 1;
                    kEffective(:,j) = kEffective(:,j)+ (elementK.'*localGradient).'*dJ;
                end
            end
        end
    end
    V = Lx*Ly*Lz;
    kEffective = kEffective/V;
    kNormalized = kEffective/kSolid;
end
function [Ke,Bgp,detJ,Fe0] = hex8_periodic(Xe,signs,gp)
    Ke = zeros(8,8);
    Fe0 = zeros(8,3);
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
                J = Xe.'*dN;
                detJ(a,b,c) = det(J);
                if detJ(a,b,c) <= 0
                    error('Non-positive Jacobian.');
                end
                B = (dN/J).';
                Bgp{a,b,c} = B;
                Ke = Ke + (B.'*B)*detJ(a,b,c);
                Fe0 = Fe0 + B.'*detJ(a,b,c);
            end
        end
    end
end
