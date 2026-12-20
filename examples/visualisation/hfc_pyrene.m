% Example of carbon hyperfine tensor visualisation for
% pyrene cation radical. Both plots use a scale of
% 0.2 angstroms per gauss for the Gaussian tensors.
%
% ilya.kuprov@weizmann.ac.il

function hfc_pyrene()
    
% Read the Gaussian log
props=gparse('pyrene_cation.log');

% Do the visualisation
kfigure(); 
subplot(1,2,1);
options.style='ellipsoids';
hfc_display(props,{'C'},0.2,[],options);
set(gca,'CameraPosition',[40 40 40]);
ktitle('ellipsoids');
subplot(1,2,2);
options.style='harmonics';
hfc_display(props,{'C'},0.2,[],options);
set(gca,'CameraPosition',[40 40 40]);
ktitle('spherical harmonics');
scale_figure([1.875 1.125]);

end

