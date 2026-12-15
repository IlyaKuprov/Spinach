% Methyl proton to carbon polarisation transfer in spinning L-alanine,
% optimised by HADES and by LBFGS-GRAPE on the adaptive 64-point coil
% map across a three-by-three grid of proton and carbon transmitter
% offsets, followed by the chemical shift response of the HADES pulse:
% the calculations of Figure 3 (bottom) and Figure 4A in Lindale,
% Sarkar, and Reif, arXiv:2612.01801v1. The ensemble has 129,600 members
% (Table 1), of which one HADES objective uses 800.
%
% Spinach LBFGS-GRAPE replaces the SIMPSON CG-GRAPE of the paper. Both
% optimisers start from the same pulse and report their progress to the
% console. The fixed monitor set of HADES is the central shift pair, all
% crystallites and rotor phases, and half of the outer coil layer. The
% transfers of both final pulses on the complete ensemble are printed at
% the end. The powder and RF tables, and the differences from the
% deposited SPINFORGE model, are in data/README.md.
%
% The shift response is the signed transfer on the full on-resonance
% ensemble, scanned over a 29-by-29 grid of transmitter offsets (a chosen
% discretisation) and plotted relative to its maximum. The model has a
% 0.5 us probe response, Figure 4 of the paper a 0.4 us rise time.
%
% This example was not run at full size. A reduced version was run (15
% HADES iterations, no LBFGS, map on the nine training offsets), in which
% the mean of the map reproduced the shift-grid objective of the same
% pulse to rounding. One objective call on the full ensemble takes about
% a minute on 64 workers.
%
% talos@spindynamics.org

function alanine_64p_cs()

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

% Transmitter offsets of the ensemble in ppm, proton then carbon
offsets={[-1 0 1],[-7.5 0 7.5]};

% Reference offset axes enter the Hamiltonian with a minus sign
control.off_ops={control.rho_init{1},full(operator(spin_system,'Lz','13C'))};
control.offsets={-freq(1)*offsets{1},-freq(4)*offsets{2}};

% Read the published powder quadrature and axial/radial probe elements
data_dir=fullfile(fileparts(mfilename('fullpath')),'data');
powder=readmatrix(fullfile(data_dir,'ref_rep3_25.txt'));
powder=powder(2:end,:);
powder_weights=powder(:,4);
stem=fullfile(data_dir,'ref_0p7a_64p_');
coil_weights=readmatrix([stem 'weights.txt']);
labels={'Hx','Hy','Cx','Cy'};
fits=cell(1,4);
for k=1:4
    fits{k}=readmatrix([stem labels{k} 'fit.txt']);
end

% Waveform time grid, including the final endpoint
dt=0.5e-6;
duration=120e-6;
times=(0:round(duration/dt))*dt;

% Rotor phase on that grid, and three initial rotor phases
rate=100e3;
rotor_phase=2*pi*rate*times;
phases=deg2rad([0 120 240]);
nphase=numel(phases);
ncoil=numel(coil_weights);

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

% Train on 32 coil elements (Table 1), grouped by rotor phase and shift
ntrain=32;
control.hades_groups=@(C)(drift_phase(C)+nphase*(C(:,4)-1)).*(coil_id(C)<=ntrain);

% Monitor half the outer layer at the nearest-to-zero shift pair
[~,h_centre]=min(abs(offsets{1}));
[~,c_centre]=min(abs(offsets{2}));
centre=h_centre+numel(offsets{1})*(c_centre-1);
control.hades_check=@(C)(C(:,4)==centre)&(coil_id(C)<=ncoil/6);

% Seed both methods with the same Cartesian input interpolated from 2 us knots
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

% Run HADES from the starting pulse
hades=optimcon(spin_system,control);
[hades_hz,hades_data]=fmaxnewton(hades,@grape_xy,guess_hz);

% Same starting pulse for LBFGS, in well-scaled coordinates
control=rmfield(control,{'hades_groups','hades_check','hades_sigma',...
                         'hades_step','hades_length'});
scale_hz=1e5;
control.pwr_levels=2*pi*scale_hz;
control.method='lbfgs';
control.max_iter=8;
lbfgs=optimcon(spin_system,control);
lbfgs_pulse=fmaxnewton(lbfgs,@grape_xy,guess_hz/scale_hz);

% Report both final pulses on the complete physical ensemble
[~,value]=grape_xy(lbfgs_pulse,lbfgs);
fprintf('Final full-ensemble transfer: HADES %.4f%%, LBFGS %.4f%%.\n',...
        100*hades_data.fx_sep_pen(1),100*value(1));

% Shift axes of the response map and the nine training offsets
h_ppm=-7:0.5:7;
c_ppm=-52.5:3.75:52.5;
[c_train,h_train]=meshgrid(offsets{2},offsets{1});

% Compile one on-resonance pair, the two offset values stay live
control.offsets={0,0};
mapper=optimcon(spin_system,control);

% Scan the HADES pulse over the shift grid on the full physical quadrature
raw=zeros(numel(h_ppm),numel(c_ppm));
for k=1:numel(c_ppm)
    for n=1:numel(h_ppm)
        mapper.control.offsets={-freq(1)*h_ppm(n),-freq(4)*c_ppm(k)};
        [~,value]=grape_xy(hades_hz/scale_hz,mapper);
        raw(n,k)=value(1);
    end
end

% Plot the signed transfer relative to its maximum on the grid
kfigure();
imagesc(c_ppm,h_ppm,raw/max(raw,[],'all'));
set(gca,'YDir','normal');
hold on;
markers=plot(c_train(:),h_train(:),'ko','MarkerFaceColor','w','MarkerSize',5);
kxlabel('$^{13}$C transmitter shift (ppm)');
kylabel('$^1$H transmitter shift (ppm)');
kcolourbar('$\Phi/\max_{\rm grid}\Phi$');
klegend(markers,{'Training offsets'},'Location','northoutside');

end

