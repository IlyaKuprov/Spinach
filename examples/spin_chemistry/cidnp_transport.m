% CIDNP transport from a radical pair to a diamagnetic product.
% Singlet recombination transfers the proton and traces out both
% electrons. Triplet recombination populates a spin-free sink.
% The signal is the concentration-weighted product proton Iz.
%
% ilya.kuprov@weizmann.ac.il

function cidnp_transport()

% Magnetic field and spin inventory
sys.magnet=1; sys.isotopes={'E','E','1H','1H'};

% Radical pair, diamagnetic product and triplet sink
inter.chem.parts={1:3,4,[]}; inter.chem.concs=[1 0 0];

% Spin-selective recombination rates (1/s) and atom matching
inter.chem.reactions={...
    struct('reactants',1,'products',2,'matching',[3 4],'rate',2,...
           'selector',{{'singlet',[1 2]}}),...
    struct('reactants',1,'products',3,'matching',zeros(0,2),'rate',3,...
           'selector',{{'triplet',[1 2]}})};

% Basis set
bas.formalism='sphten-liouv'; bas.approximation={'none','none','none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Effective electron offsets and isotropic hyperfine coupling (rad/s)
H=2*operator(spin_system,'Lz',1)+1.7*operator(spin_system,'Lz',2)...
  +1.2*operator(spin_system,{'Lz','Lz'},{1,3})...
  +0.6*operator(spin_system,{'L+','L-'},{1,3})...
  +0.6*operator(spin_system,{'L-','L+'},{1,3});

% Kinetics superoperator
K=kinetics(spin_system);

% Unit-concentration electron singlet with an unpolarised nucleus
rho=4*singlet(spin_system,1,2);

% Detect longitudinal proton magnetisation in the product
coil=coil_state(spin_system,'Lz',4);

% Time grid (seconds)
time_grid=linspace(0,3,301); dt=time_grid(2)-time_grid(1);

% Propagate the reacting spin system
traj=evolution(spin_system,H+1i*K,[],rho,dt,numel(time_grid)-1,'trajectory');

% Concentrations of all three species
concs=zeros(numel(time_grid),3);
for n=1:numel(time_grid)
    concs(n,:)=real(chem_concs(spin_system,traj(:,n)));
end

% Concentration-weighted product proton signal
signal=real(coil'*traj);

% Report concentration balance and final magnetisation
fprintf('maximum concentration-balance error %.6g\n',max(abs(sum(concs,2)-1)));
fprintf('final conc.-weighted product Iz %.6g\n',signal(end));

% Species concentrations
kfigure(); subplot(2,1,1); plot(time_grid,concs); kgrid;
kxlabel('time, seconds'); kylabel('concentration');
klegend({'radical pair','singlet product','triplet sink'});

% Nuclear polarisation transferred to the product
subplot(2,1,2); plot(time_grid,signal); kgrid;
kxlabel('time, seconds'); kylabel('conc.-weighted product $I_z$');

end

