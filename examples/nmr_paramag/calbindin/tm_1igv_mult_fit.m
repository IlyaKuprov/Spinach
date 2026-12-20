% Multipole expansion centre (Angstroms) and susceptibility tensor
% fitted to experimental PCS data kindly provided by Gottfried Otting
% (Australian National University). The fit includes rank-one and
% rank-two moments in addition to the fixed monopole.
%
% ilya.kuprov@weizmann.ac.il
% e.suturina@bath.ac.uk

function tm_1igv_mult_fit()

% Load experimental data
load('tm_1igv_pcs.mat','expt_pcs','x','y','z');

% Solve the inverse problem
[mxyz,chi,~,pred_pcs]=ilpcs([x y z],expt_pcs,[0 1 2],[-5 5 -15]);

% Plot experimental vs predicted PCS
kfigure(); plot(expt_pcs,pred_pcs,'bo'); hold on; kgrid;
plot([min(expt_pcs) max(expt_pcs)],[min(expt_pcs) max(expt_pcs)],'r-');
kxlabel('Experimental PCS, ppm'); kylabel('Predicted PCS, ppm');
xlim([min([expt_pcs; pred_pcs]) max([expt_pcs; pred_pcs])]);
ylim([min([expt_pcs; pred_pcs]) max([expt_pcs; pred_pcs])]);

% Report the parameters
disp('Susceptibility tensor:'); disp(chi);
disp('Multipole expansion centre (Å):'); disp(mxyz);

end

