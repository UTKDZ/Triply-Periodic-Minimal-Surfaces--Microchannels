% Function: extracts a watertight triangle mesh of the region phi < 0 and returns solid volume, porosity, dimensions, edge and shell counts, triangle quality and voxel connectivity in a struct.

function M = extract_solid_mesh(phi,x,y,z)
    [X,Y,Z] = meshgrid(x,y,z);
    solidField = -phi;
    fvS = isosurface(X,Y,Z,solidField,0);
    fvC = isocaps(X,Y,Z,solidField,0,'above');
    if isempty(fvS.faces), error('No solid surface extracted.'); end
    vAll = [fvS.vertices; fvC.vertices];
    fAll = [fvS.faces; fvC.faces + size(fvS.vertices,1)];
    [vertices,~,idx] = uniquetol(vAll,1e-8,'ByRows',true);
    faces = idx(fAll);
    nBefore = size(faces,1);
    ok = faces(:,1)~=faces(:,2) & faces(:,2)~=faces(:,3) & faces(:,1)~=faces(:,3);
    faces = faces(ok,:);
    M.degenerateRemoved = nBefore - size(faces,1);
    Vsigned = signed_volume(vertices,faces);
    if Vsigned < 0
        faces = faces(:,[1 3 2]);
        Vsigned = -Vsigned;
    end
    M.fv.vertices = vertices; M.fv.faces = faces;
    M.Vs = Vsigned;
    M.dims = max(vertices,[],1) - min(vertices,[],1);
    M.Vdomain = prod(M.dims);
    M.porosity = 100*(1 - M.Vs/M.Vdomain);
    M.nVert = size(vertices,1);
    M.nTri = size(faces,1);
    E = sort([faces(:,[1 2]); faces(:,[2 3]); faces(:,[3 1])],2);
    [Eu,~,eid] = unique(E,'rows');
    ec = accumarray(eid,1);
    M.boundaryEdges = nnz(ec==1);
    M.manifoldEdges = nnz(ec==2);
    M.nonManifoldEdges = nnz(ec>2);
    G = graph(Eu(:,1),Eu(:,2));
    cc = conncomp(G);
    M.nMeshComp = numel(unique(cc(unique(faces(:)))));
    v1 = vertices(faces(:,1),:); v2 = vertices(faces(:,2),:); v3 = vertices(faces(:,3),:);
    A = 0.5*sqrt(sum(cross(v2-v1,v3-v1,2).^2,2));
    l2 = sum((v2-v1).^2,2) + sum((v3-v2).^2,2) + sum((v1-v3).^2,2);
    q = 4*sqrt(3)*A./l2;
    qs = sort(q);
    M.qMin = qs(1);
    M.q01 = qs(max(1,round(0.01*numel(qs))));
    M.fracBadQ = mean(q < 0.1);
    M.minArea = min(A);
    M.meanArea = mean(A);
    [~,cnt] = solid_components(phi < 0);
    M.nSolidComp = numel(cnt);
    M.largestFrac = 100*max(cnt)/sum(cnt);
    ext = [x(end)-x(1), y(end)-y(1), z(end)-z(1)];
    M.valid = M.boundaryEdges==0 && M.nonManifoldEdges==0 && all(abs(M.dims-ext)<1e-6) && M.Vs>0;
end
