% Per-call cost of the L-alanine polarisation transfer benchmark of
% Lindale, Sarkar, and Reif, arXiv:2612.01801v1, Figure 3 and Table 1.
% For each of the three physical ensembles (eight-point coil map,
% 64-point coil map, 64-point coil map with nine shift pairs), this
% example times one HADES batch (cold, then warm on the same cases),
% the fixed monitor, and the full objective at the common starting
% pulse, and the full GRAPE gradient on the two on-resonance ensembles.
% The gradient of the shift-grid ensemble covers nine times the cases
% of the 64-point one and is not run. No optimiser is run.
%
% The powder and RF tables, and the differences from the deposited
% SPINFORGE model, are in data/README.md.
%
% Seconds per call on 64 workers, with no other job on the machine:
%
%   ensemble              batch cold/warm   monitor   full value   full gradient
%   8-point                  0.97/0.40        0.40        1.49          58.9
%   64-point                 3.63/0.56        1.51        8.81         472.5
%   64-point, 9 shifts       3.67/0.62        1.53       57.47        not run
%
% Calculation time: about 11 minutes on 64 workers.
%
% talos@spindynamics.org

function alanine_timing()

% CSA anisotropy (ppm), asymmetry, and passive frame (degrees); carriers are 1.14/28.31 ppm
csa=[ -4.94  0.34   137.35   55.00   49.83;...
      -4.94  0.34  -123.21   97.26   17.75;...
      -4.94  0.34   -65.02  130.10  -43.55;...
     -29.47  0.63   -83.41   99.03   14.39];

% Dipolar pairs, b (Hz), and passive Euler angles (degrees)
dd=[1 2 -21439.31  0   70.34  -17.73;...
    1 3 -21439.31  0   12.22  -46.54;...
    1 4  -7639.53  0   41.50    8.86;...
    2 3 -21439.31  0   49.92  169.96;...
    2 4  -7639.53  0   78.30  144.66;...
    3 4  -7639.53  0  146.90   40.03];

% Match the reference's Larmor frequencies in MHz
sys.isotopes={'1H','1H','1H','13C'};
sys.magnet=2*pi*800e6/spin('1H');
freq=800*[1 1 1 10.7084/42.57747892];

% Process pool of the reported timings
sys.parallel={'processes',64};

% Shift tensors relative to the on-resonance transmitter
for n=1:4

    % Tabulated angles are passive, Spinach angles are active
    angles=euler_inv(deg2rad(csa(n,3:5)));

    % Positive shift of the reference in Hz to Spinach ppm
    scale=-2*pi*freq(n)*1e6/(sys.magnet*spin(sys.isotopes{n}));

    % Haeberlen-Mehring anisotropy is 3/2 of the tabulated reduced one
    inter.zeeman.matrix{n}=scale*anas2mat(0,1.5*csa(n,1),csa(n,2),...
                                          angles(1),angles(2),angles(3));

end

% Axial dipolar tensors in Hz, same angle convention
inter.coupling.eigs=cell(4);
inter.coupling.euler=cell(4);
for n=1:size(dd,1)
    inter.coupling.eigs{dd(n,1),dd(n,2)}=dd(n,3)*[-1 -1 2];
    inter.coupling.euler{dd(n,1),dd(n,2)}=euler_inv(deg2rad(dd(n,4:6)));
end

% Exact Zeeman-Hilbert basis
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Select the high-field NMR frame
spin_system=assume(spin_system,'nmr');

% Four transverse control operators
control.isotopes={'1H','13C'};
control.channels=[1 1 2 2];
control.operators={full(operator(spin_system,'Lx','1H')),...
                   full(operator(spin_system,'Ly','1H')),...
                   full(operator(spin_system,'Lx','13C')),...
                   full(operator(spin_system,'Ly','13C'))};

% Transfer the sum of proton polarisation to carbon X magnetisation
control.rho_init={full(operator(spin_system,'Lz','1H'))};
target=control.operators{3};
control.rho_targ={target/hdot(target,target)};

% Read the published powder quadrature
data_dir=fullfile(fileparts(mfilename('fullpath')),'data');
powder=readmatrix(fullfile(data_dir,'ref_rep3_25.txt'));
powder=powder(2:end,:);
powder_weights=powder(:,4);

% Waveform time grid, including the final endpoint
dt=0.5e-6;
duration=120e-6;
times=(0:round(duration/dt))*dt;

% Rotor phase on that grid, and three initial rotor phases
rate=100e3;
rotor_phase=2*pi*rate*times;
phases=deg2rad([0 120 240]);
nphase=numel(phases);

% Rotational basis and active crystallite orientations
[H,Q]=hamiltonian(spin_system);
cryst=euler_inv(deg2rad(powder(:,1:3)));

% Drifts per crystallite and initial rotor phase; the reference rotor tilt adds pi
control.drifts=cell(1,size(powder,1)*nphase);
for n=1:size(powder,1)
    for j=1:nphase
        aniso=rotor_orient(Q,[sqrt(2/3) 0 sqrt(1/3)],cryst(n,:),...
                           pi+phases(j)+rotor_phase);
        control.drifts{j+nphase*(n-1)}=cellfun(@(A)full(H+A),aniso,...
                                               'UniformOutput',false);
    end
end

% Common starting pulse, a Cartesian input interpolated from 2 us knots
rng(42017,'twister');
knots=linspace(0,times(end),round(duration/2e-6)+1);
peak=[120e3;80e3].*(0.25+0.75*rand(2,1));
amps=peak.*rand(2,numel(knots));
amps(:,[1 end])=0;
wave=amps.*exp(1i*2*pi*rand(2,numel(knots)));
wave=interp1(knots,wave.',times,'linear').';
guess_hz=[real(wave(1,:));imag(wave(1,:));real(wave(2,:));imag(wave(2,:))];

% Pair-node GRAPE integration and value-only HADES on the same 241 RF nodes
control.pwr_levels=2*pi;
control.integrator='trapezium';
control.pulse_dt=dt*ones(1,numel(times)-1);
control.freeze=false(size(guess_hz));
control.freeze(:,[1 end])=true;
control.penalties={'none'};
control.p_weights=0;
control.plotting={};
control.method='hades';
control.max_iter=3000;
control.hades_length=15;
control.hades_sigma=250;
control.hades_step=0.01*norm(guess_hz(:),2);

% The three ensembles of Figure 3: coil map, offsets in ppm, training elements
coils={'0p7u_8p','0p7a_64p','0p7a_64p'};
grids={{0,0},{0,0},{[-1 0 1],[-7.5 0 7.5]}};
ntrain=[8 32 32];
for t=1:3

    % Reference offset axes enter the Hamiltonian with a minus sign
    control.off_ops={control.rho_init{1},full(operator(spin_system,'Lz','13C'))};
    control.offsets={-freq(1)*grids{t}{1},-freq(4)*grids{t}{2}};

    % Read the axial and radial probe elements of this coil map
    stem=fullfile(data_dir,['ref_' coils{t} '_']);
    coil_weights=readmatrix([stem 'weights.txt']);
    labels={'Hx','Hy','Cx','Cy'};
    fits=cell(1,4);
    for k=1:4
        fits{k}=readmatrix([stem labels{k} 'fit.txt']);
    end
    ncoil=numel(coil_weights);

    % Bound the programmed RF before the 0.5 microsecond probe response
    limits=2*pi*[160e3 80e3];
    pole=exp(-dt/0.5e-6);
    nfall=min(numel(times)-1,ceil(log(eps)/log(pole)));
    impulse=(1-pole)*pole.^(0:nfall);
    control.distortion=cell(ncoil*nphase,3);
    control.distortion(:,1)={@(w)amp_tanh(w,limits)};
    control.distortion(:,2)={@(w)firf(w,impulse)};

    % Apply the fitted complex transmit gain at the matching rotor phase
    for j=1:nphase

        % The four fits tabulate sinusoid amplitude, phase in radians, and DC component
        field=cell(1,4);
        for k=1:4
            field{k}=-(fits{k}(:,1).*sin(phases(j)+rotor_phase+fits{k}(:,2))+fits{k}(:,3));
        end

        % Assemble the two complex channel gains for each volume element
        for k=1:ncoil
            gain=[complex(field{1}(k,:),field{2}(k,:));...
                  complex(field{3}(k,:),field{4}(k,:))];
            control.distortion{k+ncoil*(j-1),3}=@(w)rf_gain(w,gain);
        end

    end

    % Joint weight assigns zero to mismatched drift and RF rotor phases
    coil_id=@(C)1+mod(C(:,6)-1,ncoil);
    drift_phase=@(C)1+mod(C(:,2)-1,nphase);
    coil_phase=@(C)1+floor((C(:,6)-1)/ncoil);
    control.ens_weights=@(C)powder_weights(1+floor((C(:,2)-1)/nphase)).*...
                            coil_weights(coil_id(C)).*(drift_phase(C)==coil_phase(C));

    % Train on the Table 1 coil populations grouped by phase and shift
    control.hades_groups=@(C)(drift_phase(C)+nphase*(C(:,4)-1)).*(coil_id(C)<=ntrain(t));

    % Monitor half the outer layer at the nearest-to-zero shift pair
    [~,h_centre]=min(abs(grids{t}{1}));
    [~,c_centre]=min(abs(grids{t}{2}));
    centre=h_centre+numel(grids{t}{1})*(c_centre-1);
    control.hades_check=@(C)(C(:,4)==centre)&(coil_id(C)<=ncoil/6);

    % Compile the ensemble, take its weights, one batch, and the monitor
    oc_system=optimcon(spin_system,control);
    weights=oc_system.control.ens_weights;
    batch=weights.*(oc_system.control.hades_groups==1);
    supports={batch,batch,weights.*oc_system.control.hades_check,weights};

    % Time the batch cold and warm, the monitor, and the full objective
    elapsed=NaN(1,5);
    for k=1:4

        % Switch the support, then time one value call
        oc_system.control.ens_weights=supports{k};
        timer=tic;
        [~,~]=grape_xy(guess_hz,oc_system);
        elapsed(k)=toc(timer);

    end

    % Time the full gradient on the two on-resonance ensembles
    if t<3
        timer=tic;
        [~,~,~]=grape_xy(guess_hz,oc_system);
        elapsed(5)=toc(timer);
    end

    % Report seconds per call
    fprintf(['%s, %d shift pairs, %d cases: batch cold/warm %.2f/%.2f s, ' ...
             'monitor %.2f s, full value %.2f s, full gradient %.1f s\n'],...
            coils{t},numel(grids{t}{1})*numel(grids{t}{2}),nnz(weights),elapsed);

end

end

