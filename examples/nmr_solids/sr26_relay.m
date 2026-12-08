% Direct and relayed longitudinal transfer in a model silicon
% network, using the Grenoble SR26 and S3 trains. The direct-only
% and relay-only models share the same shifts and crystal orientation.
% This single-crystal example uses DQ selection between identical arms.
%
% Pulse schedules: dnp-grenoble revision
% fa4d4d9ec2f49aed9a01bac7343f9e166121ad34,
% homonuclear_recoupling/SR26_CC.in (fumarate, cf. Teymoori et al.,
% J. Magn. Reson. 261, 205-220, Fig. 3c,
% https://doi.org/10.1016/j.jmr.2015.09.004) and
% homonuclear_recoupling/S3SR26_SiSi_varydist.in (silicon DQ buildup).
% This model adds a relay spin and does not replicate either powder result.
%
% talos@spindynamics.org

function sr26_relay()

% Magnetic field and isotope specification
sys.magnet=2*pi*400e6/spin('1H');
sys.isotopes={'29Si','29Si','29Si'};

% Model shifts
inter.zeeman.scalar={-60 60 0};

% Dipolar geometry (Angstroms)
positions=[0.0 0.0 0.0;...
           4.2 0.0 0.0;...
           2.0 2.1 0.4];

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Parallel pool options
sys.parallel={'processes',2};

% Single-crystal MAS parameters
parameters.rate=10000;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.grid='single_crystal';
parameters.max_rank=6;
parameters.spins={'29Si'};

% Repeat counts
parameters.counts=0:6;

% SR26 composite elements from the source schedules
[sr26_phase,sr26_rf,sr26_width]=rsequence(4,26,11,1,...
                                          parameters.rate,'90270_pulse',...
                                          'homo_double_quantum_nupicycle');

% S3 chronology from the source schedules
s3_phase=deg2rad([270 450 270 90 270 90 450 270 450 270 90 270]).';
s3_turns=repmat([1 3/4 1/4],1,4);

% Both schedules have 16 rotor periods per arm, with two arms per count
time=32e3*parameters.counts/parameters.rate;

% Keep only the direct link or both relay links
pairs={[1 2],[1 3; 2 3]};

% Preallocate the transfer curves
curves=zeros(4,numel(time));

% Compare both pulse trains on each network
for n=1:2

    % Start this network with an empty table of dipolar tensors
    inter.coupling.matrix=cell(3);

    % Populate the couplings for the selected links
    for k=1:size(pairs{n},1)

        % Locate the two sites of the dipolar link
        src=pairs{n}(k,1);
        dst=pairs{n}(k,2);

        % Compute the interaction tensor and store it in Hz
        [~,~,~,~,Q]=xyz2dd(positions(src,:),positions(dst,:),...
                           sys.isotopes{src},sys.isotopes{dst});
        inter.coupling.matrix{src,dst}=Q/(2*pi);

    end

    % Spinach housekeeping
    spin_system=create(sys,inter);
    spin_system=basis(spin_system,bas);

    % Prepare and detect longitudinal magnetisation on different sites
    parameters.rho0=state(spin_system,'Lz',1);
    parameters.coil=-coil_state(spin_system,'Lz',2);

    % SR26 pulse parameters
    parameters.sr26=true;
    parameters.phases=sr26_phase;
    parameters.rf=sr26_rf;
    parameters.widths=sr26_width;

    % Simulate SR26 transfer
    curves(n,:)=singlerot(spin_system,@relay_echo,parameters,'nmr');

    % S3 pulse parameters
    parameters.sr26=false;
    parameters.phases=s3_phase;
    parameters.rf=pi*parameters.rate;
    parameters.widths=2*s3_turns/parameters.rate;

    % Simulate S3 transfer
    curves(n+2,:)=singlerot(spin_system,@relay_echo,parameters,'nmr');

end

% Plot the signed silicon transfer
kfigure(); plot(time,real(curves).','o-');
kxlabel('Total recoupling duration, ms');
kylabel('Longitudinal transfer'); kgrid;
klegend({'SR26 pair','SR26 relay','S3 pair','S3 relay'});

end


