% One of the calculations reported in the JMR paper with Jim Prestegard:
% an eight-spin subsystem from the glucose ring of sucrose - an illustra-
% tion of incorrect viscosity of TIP3P water.
%
% The experimental value of tau_c for sucrose is around 90 ps (and this
% is correctly reproduced by OPC and TIP5P water), but TIP3P only agrees
% with Redfield theory when tau_c is set to 37 ps in the latter.
%
% Here, numerical relaxation superoperator computed from a long MD tra-
% jectory is compared with the analytical one computed using the isotro-
% pic rotational diffusion approximation.
%
%               https://doi.org/10.1016/j.jmr.2020.106891
%
% Calculation time: hours, with most of the time spent 
%                   computing MD frame Hamiltonians
%
% jpresteg@uga.edu
% ilya.kuprov@weizmann.ac.il

function sucrose_eight_spins()

% Eight-spin system
sys.magnet=14.1;
sys.isotopes={'1H','1H','1H','1H','1H','1H','1H','1H'};

% Reduced basis set
bas.formalism='sphten-liouv';
bas.approximation={'IK-0'};
bas.inter_level={3};

% Analytical relaxation theory
inter.relaxation={'redfield'};
inter.equilibrium='zero';
inter.rlx_keep='labframe';
inter.tau_c={37e-12};
inter.temperature=298;

% Run Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Set laboratory frame assumptions
spin_system=assume(spin_system,'labframe');

% Get coherent Hamiltonian
H0=hamiltonian(spin_system);

% Load MD trajectory, dims: (XYZ, spins, time)
load('suc_eight_spin_traj.mat','traj','dt');

% 50k frames is enough here
traj=traj(:,:,1:50000); ref_frame=1;

% Compute Hamiltonian for each trajectory frame
report(spin_system,'computing MD frame Hamiltonians...');
H1=cell(1,size(traj,3));
parfor n=1:size(traj,3)

    % Localise system object
    spinsys_loc=spin_system;
    
    % Hush up Spinach output
    spinsys_loc.sys.output='hush';
    
    % Pull a trajectory frame
    traj_slice=traj(:,:,n);
    
    % Set current coordinates
    spinsys_loc.inter.coordinates={double(traj_slice(:,1)'); 
                                   double(traj_slice(:,2)'); 
                                   double(traj_slice(:,3)');
                                   double(traj_slice(:,4)');
                                   double(traj_slice(:,5)');
                                   double(traj_slice(:,6)');
                                   double(traj_slice(:,7)');
                                   double(traj_slice(:,8)')}; 
    spinsys_loc.inter.pbc={}; spinsys_loc=dipolar(spinsys_loc);

    % Set laboratory frame assumptions
    spinsys_loc=assume(spinsys_loc,'labframe');

    % Get the anisotropic part of the Hamiltonian
    [~,Q]=hamiltonian(spinsys_loc); H1{n}=orientation(Q,[0,0,0]);
    
end

% Get relaxation superoperator from the MD trajectory
[R_gce,dR_gce]=ngce(spin_system,H0,H1,dt,inter.tau_c{1},0);

% Load reference frame coordinates
spin_system.inter.coordinates={double(traj(:,1,ref_frame)'); 
                               double(traj(:,2,ref_frame)'); 
                               double(traj(:,3,ref_frame)');
                               double(traj(:,4,ref_frame)');
                               double(traj(:,5,ref_frame)');
                               double(traj(:,6,ref_frame)');
                               double(traj(:,7,ref_frame)');
                               double(traj(:,8,ref_frame)')};
spin_system.inter.pbc={}; spin_system=dipolar(spin_system);

% Get analytical Redfield matrix
R_red=relaxation(spin_system);

% Get relaxation rates
gce_rates_stdm=diag(dR_gce);
gce_rates=diag(R_gce);
red_rates=diag(R_red);

% Draw a diagonal straight line
min_rate=min([gce_rates; red_rates]);
max_rate=max([gce_rates; red_rates]);
kfigure(); hold on;
plot([min_rate max_rate],...
     [min_rate max_rate],'b-');

% Plot with 95% confidence intervals
errorbar(gce_rates,red_rates,2*gce_rates_stdm,...
         'horizontal','LineStyle','none',...
         'Marker','o','Color','r');
kxlabel('relaxation rates, mol. dyn.');
kylabel('relaxation rates, rot. diff.');
xlim padded; ylim padded; kgrid; box on;

end

