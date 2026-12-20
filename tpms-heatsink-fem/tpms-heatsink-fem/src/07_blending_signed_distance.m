% Loads topopt_result.mat, upsamples the porosity field to a fine grid, extracts the 48% contour, builds the signed distance field, computes the transition weight alpha with the beta-growth function and saves blend_stage1.mat.

clear; clc; close all;
a = 2;
hf = 0.2;
lev = 0.48;
w = 2;
bandMode = 'centered';
te = 1;
minIslandArea = a^2;
ds = hf/4;
S = load('topopt_result.mat');
L = S.L;
nf = round(L/hf);
xf = ((1:nf)-0.5)*hf; yf = xf;
Fint = griddedInterpolant({S.xc,S.yc},S.Pfield,'cubic','nearest');
Pf = Fint({xf,yf});
Pf = min(max(Pf,0.25),0.75);
Pc = Pf;
fprintf('Island cleaning skipped; using original porosity field.\n');
Cm = contourc(xf,yf,Pc.',[lev lev]);
if isempty(Cm), error('No 48 %% contour found.'); end
loops = {}; k = 1;
while k < size(Cm,2)
    npt = Cm(2,k);
    loops{end+1} = Cm(:,k+1:k+npt).';
    k = k + npt + 1;
end
isClosed = cellfun(@(p) norm(p(1,:)-p(end,:)) < 1e-9, loops);
len = cellfun(@(p) sum(sqrt(sum(diff(p).^2,2))), loops);
fprintf('48 %% contour: %d curves (%d closed, %d open at the plate edge), total length %.1f mm\n', ...
numel(loops), nnz(isClosed), nnz(~isClosed), sum(len));
pts = [];
for i = 1:numel(loops)
    pts = [pts; resample_polyline(loops{i},ds)];
end
pts = unique(round(pts/1e-6)*1e-6,'rows');
[XF,YF] = ndgrid(xf,yf);
[~,dist] = dsearchn(pts,[XF(:) YF(:)]);
dist = reshape(dist,nf,nf);
sgn = ones(nf,nf); sgn(Pc < lev) = -1;
d = sgn.*dist;
[gx,gy] = gradient(d,hf);
fprintf('Median |grad d| = %.3f (should be ~1 for a distance field)\n', median(hypot(gx(:),gy(:))));
switch bandMode
    case 'centered', d_out = w/2; d_in = -w/2;
    case 'outside', d_out = w; d_in = 0;
    case 'inside', d_out = 0; d_in = -w;
    otherwise, error('Unknown bandMode');
end
t = min(max((d - d_in)/(d_out - d_in),0),1);
alpha = alpha_beta_growth(t,te);
band = (d > d_in) & (d < d_out);
fprintf('Transition band (%s, width %.1f mm) covers %.1f %% of the plate\n', ...
bandMode, w, 100*mean(band(:)));
tt = linspace(0,1,1001).';
aa = alpha_beta_growth(tt,te);
fprintf('alpha(0) = %.2e, alpha(1) = %.12f, monotone: %d\n', aa(1), aa(end), all(diff(aa) >= 0));
if te == 1
    fprintf('max |alpha - (3t^2 - 2t^3)| = %.2e\n', max(abs(aa - (3*tt.^2 - 2*tt.^3))));
end
e0 = 1e-6;
fprintf('alpha/t at t=0: %.1e, (1-alpha)/(1-t) at t=1: %.1e (both should be ~0)\n', ...
alpha_beta_growth(e0,te)/e0, (1-alpha_beta_growth(1-e0,te))/e0);
figure('Name','Stage 4, steps 1-4');
subplot(2,2,1);
imagesc(xf,yf,100*Pc.'); set(gca,'YDir','normal'); axis equal tight; colorbar; hold on;
contour(xf,yf,Pc.',[lev lev],'k','LineWidth',1.2);
title('Porosity (%) and 48 % contour');
subplot(2,2,2);
imagesc(xf,yf,d.'); set(gca,'YDir','normal'); axis equal tight; colorbar; hold on;
contour(xf,yf,d.',unique([d_in 0 d_out]),'k');
title('Signed distance d (mm), lines at d_{in}, 0, d_{out}');
subplot(2,2,3);
imagesc(xf,yf,alpha.'); set(gca,'YDir','normal'); axis equal tight; colorbar;
title('\alpha (1 = outer TPMS, 0 = inner TPMS)');
subplot(2,2,4);
plot(tt,aa,'LineWidth',1.5); hold on; plot(tt,3*tt.^2-2*tt.^3,'--'); grid on;
legend('Eq. 14','3t^2-2t^3','Location','southeast'); xlabel('t'); ylabel('\alpha');
save('blend_stage1.mat','xf','yf','hf','L','a','lev','Pf','Pc','d','t','alpha', ...
'd_in','d_out','w','bandMode','te');
function al = alpha_beta_growth(t,te)
    al = (1 + (te-t)/(te-0.5)) .* (t/te).^(te/(te-0.5));
end
function q = resample_polyline(p,ds)
    s = [0; cumsum(sqrt(sum(diff(p).^2,2)))];
    keep = [true; diff(s) > 1e-12];
    p = p(keep,:); s = s(keep);
    if numel(s) < 2, q = p; return; end
    sn = unique([(0:ds:s(end)).'; s(end)]);
    q = [interp1(s,p(:,1),sn), interp1(s,p(:,2),sn)];
end
