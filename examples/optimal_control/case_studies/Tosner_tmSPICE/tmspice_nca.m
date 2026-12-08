% Reduced tmSPICE N-to-CA transfer replay after Tosner et al. (2018).
% Uses the four-spin model and two sampled trajectories from the 3.2 mm
% probe map. Reference:
%
%           https://doi.org/10.1002/anie.201805002
%
% The tabulated spatial weights already include carbon receive magnitude.
% This short replay is not the full powder or pulse design.
%
% Talos <talos@spindynamics.org>

function tmspice_nca()

% Specify the four-spin model at 850 MHz proton frequency
sys.magnet=2*pi*850e6/spin('1H');
sys.isotopes={'15N','13C','13C','13C'};
n_spins=numel(sys.isotopes);

% Process pool and output settings
sys.parallel={'processes',2};
sys.output='hush';

% Shift and anisotropy (ppm), asymmetry, and Euler angles (degrees)
iso=[0 0 118.4 -16.1];
aniso=[99 -20 -76 -20];
asym=[0.19 0.43 0.90 0.43];
shift_euler=[ 103.01350 -141.57466  65.13328;
              -81.06377   37.80482  37.44094;
             -150.38506   89.66823 -24.46362;
              -81.06377   37.80482  37.44094];

% Convert shift parameters into principal values in ppm and angles to radians
for n=1:n_spins
    inter.zeeman.eigs{n}=iso(n)+aniso(n)*[-(1+asym(n))/2 (asym(n)-1)/2 1];
    inter.zeeman.euler{n}=deg2rad(shift_euler(n,:));
end

% Six dipolar tensors: spin pairs, coupling strengths (Hz), and angles (degrees)
pairs=[1 2;1 3;1 4;2 3;2 4;3 4];
dip=[1019.17737 224.75205 207.87002 -2153.96075 -2119.03837 -476.30486];
dip_angles=[ 63.76109  113.83214;
             92.27945   88.65551;
             75.88146  149.71407;
             61.21563 -115.71998;
             88.50250   -0.56171;
            105.97922   29.37194];

% Allocate the dipolar tensor arrays
inter.coupling.eigs=cell(n_spins);
inter.coupling.euler=cell(n_spins);

% Set the principal values and orient the dipolar axis in the molecular frame
for n=1:size(pairs,1)
    inter.coupling.eigs{pairs(n,1),pairs(n,2)}=dip(n)*[-1 -1 2];
    inter.coupling.euler{pairs(n,1),pairs(n,2)}=deg2rad([dip_angles(n,[2 1]) 0]);
end

% Three scalar couplings in Hz
inter.coupling.scalar=cell(n_spins);
inter.coupling.scalar{1,2}=-11;
inter.coupling.scalar{2,3}=55;
inter.coupling.scalar{2,4}=35;

% Basis set
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);
spin_system=assume(spin_system,'labframe');

% Use two orientations, two initial phases, and six midpoints per revolution
parameters.grid=struct('alphas',[0 0],'betas',[0.45 1.15],...
                       'gammas',[0 1.7],'weights',[0.4 0.6]);
parameters.rframes={{'15N',1},{'13C',1}};
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.n_ticks=6;
parameters.n_phases=2;
parameters.n_slices=12;

% Build the rotor-resolved drift Hamiltonians and their quadrature weights
[drifts,weights]=mas_drifts(spin_system,parameters);

% Specify the two active RF channels
control.isotopes={'15N','13C'};
control.channels=[1;1;2;2];
control.operators={operator(spin_system,'Lx','15N'),operator(spin_system,'Ly','15N'),...
                   operator(spin_system,'Lx','13C'),operator(spin_system,'Ly','13C')};

% Normalised transfer operators: 15N Lx to C-alpha Lx (Frobenius norm)
rho=state(spin_system,'Lx',1);
target=coil_state(spin_system,'Lx',2);
control.rho_init={rho/norm(rho,'fro')};
control.rho_targ={target/norm(target,'fro')};

% RF scale and slice durations at 16.5 kHz MAS
control.pwr_levels=2*pi*30e3;
control.pulse_dt=ones(1,parameters.n_slices)/(parameters.n_ticks*16500);

% Drift ensemble for the undistorted pulse
control.drifts=drifts;
control.drift_weights=weights;

% Optimiser settings
control.method='lbfgs';
control.max_iter=2;
control.plotting={};

% Waveform penalty
control.penalties={'none'};
control.p_weights=0;

% Seed a reproducible waveform
rng(2018);
wave=0.25*randn(numel(control.operators),numel(control.pulse_dt));

% Compare the unity-map limit with the bare transfer
[~,bare]=grape_xy(wave,optimcon(spin_system,control));
unit_gain=ones(numel(control.isotopes),size(wave,2));
control.distortion={@(waveform)rotor_rf(waveform,unit_gain)};
[~,unity]=grape_xy(wave,optimcon(spin_system,control));

% Two six-sample probe trajectories, with nitrogen and carbon gains in rows
maps={[0.442773-0.00319435i  0.564436-0.196016i 0.648825-0.201133i ...
       0.655091+0.000655143i 0.536485+0.189028i 0.393987+0.178788i;...
       0.44231-0.0031699i    0.56383-0.195844i  0.648218-0.200969i ...
       0.654553+0.000649118i 0.536091+0.188894i 0.393699+0.178681i];...
      [0.560875+0.0224739i   0.705408-0.128776i 0.792774-0.143677i ...
       0.813989+0.0206696i   0.697284+0.215611i 0.525179+0.213355i;...
       0.560318+0.0224477i   0.704678-0.128774i 0.79207-0.143651i ...
       0.81335+0.0206307i    0.696781+0.215473i 0.5248+0.213234i]};

% Receive-inclusive spatial weights for the two trajectories
spatial_weights=[0.0580128;0.0720874];

% Replicate and weight each physical drift outside the rotor stack for both maps
control.drifts=repelem(drifts,numel(maps));
control.drift_weights=kron(weights,spatial_weights);

% Allocate the distortion maps and sampled gains
sampled=cell(numel(maps),parameters.n_phases);
distortions=cell(size(sampled));

% Tick shift between initial rotor phases
tick_shift=parameters.n_ticks/parameters.n_phases;

% Link the maps to the rotor phase of each drift
for n=1:parameters.n_phases

    % Shift the drift tick midpoints by the initial rotor phase
    tick=mod((0:(parameters.n_slices-1))+(n-1)*tick_shift,...
             parameters.n_ticks)+0.5;

    % Sample both probe trajectories for this starting phase
    for k=1:numel(maps)

        % Interpolate the periodic samples at the drift tick midpoints
        map_ticks=linspace(0,parameters.n_ticks,size(maps{k},2)+1);
        gain=interp1(map_ticks,[maps{k} maps{k}(:,1)].',tick,'linear').';

        % Reuse the sampled gain array for energy evaluation and RF distortion
        sampled{k,n}=gain;
        distortions{k,n}=@(waveform)rotor_rf(waveform,gain);

    end

end

% Pair each RF distortion with its matching drift
control.distortion=repmat(distortions(:),numel(parameters.grid.weights),1);
control.ens_corrs={'dist_drift'};

% Nitrogen and carbon offset ensembles in Hz
control.off_ops={operator(spin_system,'Lz','15N'),...
                 operator(spin_system,'Lz','13C')};
control.offsets={[-500 500],[-600 600]};

% Spinach optimal-control housekeeping
spin_system=optimcon(spin_system,control);

% Initial transfer on the linked, receive-weighted ensemble
[~,before]=grape_xy(wave,spin_system);

% Optimise briefly on the linked ensemble
wave=fmaxnewton(spin_system,@grape_xy,wave);

% Evaluate the optimised transfer
[~,after]=grape_xy(wave,spin_system);

% Allocate energy values on the same spatial ensemble
energy=zeros(size(sampled));

% Integrate the squared angular-frequency drive over the pulse
for n=1:numel(energy)
    rf=control.pwr_levels*rotor_rf(wave,sampled{n});
    energy(n)=sum(sum(rf.^2,1).*control.pulse_dt);
end

% Average over rotor phase and space; the normalised powder weights sum to one
avg_energy=dot(mean(energy,2),spatial_weights)/sum(spatial_weights);

% Report transfer and delivered angular RF energy
disp(['Bare and unity transfer: ' num2str([bare(1) unity(1)],' %.9g')]);
disp(['Linked transfer before and after optimisation: '...
      num2str([before(1) after(1)],' %.9g')]);
disp(['Delivered angular RF energy: ' num2str(avg_energy,'%.9g') ' rad^2/s']);

end


