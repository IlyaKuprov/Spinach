% Shielding tensor visualisation.
%
% ilya.kuprov@weizmann.ac.il

function shielding()

% Read Gaussian log
props=gparse('shielding.out');

% Get connectivity matrix
conmatrix=conmat(props.std_geom,1.6);

% Add long bonds
conmatrix(5,[1 20 24 28])=1;
conmatrix(7,[1 8 12 16])=1;
conmatrix(6,[1 32 36 40])=1;
conmatrix(1,[3 4 5 6 7])=1;

% Plotting
kfigure();
cst_display(props,{'Rh','P'},0.01,conmatrix)

end
