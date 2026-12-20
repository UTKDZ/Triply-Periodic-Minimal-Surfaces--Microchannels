% Loads the four solid_*.mat results, tabulates volume, porosity, size, connectivity, mesh validity and triangle quality, writes comparison_table.csv and reports the volume spread between the structures.

clear; clc;
suffix = '';
names = {'P','G','GP','PG'};
labels = {'Gradient P'; 'Gradient G'; 'G-P'; 'P-G'};
rows = cell(1,4);
for s = 1:4
    R = load(['solid_' names{s} suffix '.mat'],'M');
    rows{s} = R.M;
end
col = @(fn) cellfun(@(m) m.(fn),rows).';
Vs = col('Vs'); por = col('porosity');
T = table(labels, Vs, por,cellfun(@(m) m.dims(1),rows).', cellfun(@(m) m.dims(2),rows).', cellfun(@(m) m.dims(3),rows).',col('nSolidComp'), col('largestFrac'), col('nMeshComp'), ...
col('boundaryEdges'), col('nonManifoldEdges'), col('nTri'),col('qMin'), col('q01'), col('fracBadQ'), col('minArea'), col('dC'),'VariableNames',{'Structure','SolidVol_mm3','Porosity_pct','X_mm','Y_mm','Z_mm', ...
'SolidComp','LargestComp_pct','MeshShells','BoundaryEdges','NonManifold','Triangles','MinQ','Q_1pct','FracQ_lt_0p1','MinArea_mm2','dC_shift'});
disp(T)
writetable(T,'comparison_table.csv');
Vmean = mean(Vs);
fprintf('\nSolid volume relative to the mean of the four structures:\n');
for s = 1:4
    fprintf(' %-11s %+.3f %%\n',labels{s},100*(Vs(s)-Vmean)/Vmean);
end
fprintf('Volume spread (max-min)/mean = %.3f %%, porosity spread = %.3f points\n', ...
100*(max(Vs)-min(Vs))/Vmean, max(por)-min(por));
fprintf('Mean porosity of the optimized field = %.3f %%\n',rows{1}.refPorosity);
fprintf('Mesh porosity minus that reference (points): '); fprintf('%+.2f ',por-rows{1}.refPorosity); fprintf('\n');
if (max(Vs)-min(Vs))/Vmean > 0.01
    fprintf('Spread > 1 %%: investigate before comparing thermal results.\n');
end
