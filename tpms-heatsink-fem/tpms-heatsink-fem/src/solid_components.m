% Function: labels the 6-connected components of a 3D logical array and returns the voxel count of each component.

function [lab,cnt] = solid_components(mask)
    idx = find(mask);
    N = numel(idx);
    id = zeros(size(mask));
    id(idx) = 1:N;
    a = id(1:end-1,:,:); b = id(2:end,:,:); k = a>0 & b>0; s1 = a(k); t1 = b(k);
    a = id(:,1:end-1,:); b = id(:,2:end,:); k = a>0 & b>0; s2 = a(k); t2 = b(k);
    a = id(:,:,1:end-1); b = id(:,:,2:end); k = a>0 & b>0; s3 = a(k); t3 = b(k);
    s = [s1; s2; s3]; t = [t1; t2; t3];
    G = graph(s,t,ones(numel(s),1),N);
    bins = conncomp(G); bins = bins(:);
    lab = zeros(size(mask));
    lab(idx) = bins;
    cnt = accumarray(bins,1);
end
