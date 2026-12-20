% Builds a 30x30x30 Hex8 voxel mesh of a P-type TPMS cell at C = 0.069716, classifies solid and void elements from the implicit field, reports porosity, plots the surface and runs a porosity convergence study over mesh resolution.

clc
clear
close all
Lx = 10;
Ly = 10;
Lz = 10;
nx = 30;
ny = 30;
nz = 30;
dx = Lx/nx;
dy = Ly/ny;
dz = Lz/nz;
nnode = (nx+1)*(ny+1)*(nz+1);
nel = nx*ny*nz;
ndof = 1;
[xn,yn,zn] = ndgrid(linspace(0,Lx,nx+1),linspace(0,Ly,ny+1), linspace(0,Lz,nz+1));
nodeID = reshape(1:nnode,nx+1,ny+1,nz+1);
gcoord = [xn(:),yn(:),zn(:)];
elementNodes = zeros(nel,8);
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
C = 0.069716;
xv = ((1:nx)-0.5)*dx;
yv = ((1:ny)-0.5)*dy;
zv = ((1:nz)-0.5)*dz;
[xc,yc,zc] = ndgrid(xv,yv,zv);
X = xc/Lx;
Y = yc/Ly;
Z = zc/Lz;
fP = cos(2*pi*X) + cos(2*pi*Y) + cos(2*pi*Z);
phi = fP - C;
solidElement = phi(:) <= 0;
voidElement = ~solidElement;
nSolid = nnz(solidElement);
nVoid = nnz(voidElement);
porosity = 100*nVoid/nel;
kSolid = 0.112;
kVoid = 1e-6*kSolid;
elementK = kVoid*ones(nel,1);
elementK(solidElement) = kSolid;
fprintf('Number of nodes: %d\n',nnode);
fprintf('Number of elements: %d\n',nel);
fprintf('Number of DOFs: %d\n',nnode*ndof);
fprintf('Solid elements: %d\n',nSolid);
fprintf('Void elements: %d\n',nVoid);
fprintf('Calculated porosity: %.4f %%\n',porosity);
xv_plot = xc(:,1,1);
yv_plot = squeeze(yc(1,:,1));
zv_plot = squeeze(zc(1,1,:));
[xm,ym,zm] = meshgrid(xv_plot,yv_plot,zv_plot);
phim = permute(phi,[2 1 3]);
figure
p = patch(isosurface(xm,ym,zm,phim,0));
isonormals(xm,ym,zm,phim,p)
p.FaceColor = [0.2 0.6 0.8];
p.EdgeColor = 'none';
daspect([1 1 1])
view(3)
camlight
lighting gouraud
xlabel('x (mm)')
ylabel('y (mm)')
zlabel('z (mm)')
title('P-type TPMS Surface')
Nvalues = [30 60 90];
porosityConvergence = zeros(length(Nvalues),1);
for q = 1:length(Nvalues)
    N = Nvalues(q);
    xv = ((1:N)-0.5)/N;
    [X,Y,Z] = ndgrid(xv,xv,xv);
    fP = cos(2*pi*X) + cos(2*pi*Y) + cos(2*pi*Z);
    phi = fP - C;
    solid = phi <= 0;
    porosityConvergence(q) = 100*(1-nnz(solid)/numel(solid));
end
fprintf('\nPorosity convergence study:\n');
for q = 1:length(Nvalues)
    fprintf('N = %d: Porosity = %.4f %%\n',Nvalues(q),porosityConvergence(q));
end
figure
plot(Nvalues,porosityConvergence,'o-','LineWidth',1.5)
xlabel('Number of elements per direction')
ylabel('Porosity (%)')
title('TPMS Porosity Convergence')
grid on
