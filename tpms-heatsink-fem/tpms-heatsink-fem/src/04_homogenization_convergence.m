% Runs periodic_TPMS for the P-type cell at N = 20, 30, 45 and 60 to study mesh convergence of the normalized conductivity, then evaluates the Gyroid cell at C = 0.0619 with N = 45.

clc
clear
close all
Nvalues = [20 30 45 60];
C = 0.069716;
kNorm = zeros(length(Nvalues),1);
porosity = zeros(length(Nvalues),1);
for i = 1:length(Nvalues)
    N = Nvalues(i);
    fprintf('\nRunning mesh N = %d\n',N);
    [kTensor,porosity(i)] = periodic_TPMS(N,C);
    kNorm(i) = mean(diag(kTensor));
    fprintf('Porosity = %.5f %%\n',porosity(i));
    fprintf('Normalized conductivity = %.7f\n',kNorm(i));
end
relativeChange = NaN(length(Nvalues),1);
for i = 2:length(Nvalues)
    relativeChange(i) = abs(kNorm(i)-kNorm(i-1))/abs(kNorm(i))*100;
end
Results = table(Nvalues',porosity,kNorm,relativeChange,'VariableNames',{'MeshResolution','Porosity_percent','NormalizedConductivity','RelativeChange_percent'});
disp(Results)
figure
plot(Nvalues,kNorm,'o-','LineWidth',1.5)
xlabel('Elements per direction (N)')
ylabel('Normalized effective conductivity')
title('Periodic Homogenization Mesh Convergence')
grid on
[kG, porosityG] = periodic_TPMS(45, 0.061900, 'G');
disp('Gyroid porosity (%):');
disp(porosityG);
