% Methyl proton to carbon polarisation transfer in spinning L-alanine,
% optimised by HADES and by LBFGS-GRAPE on the adaptive 64-point coil
% map across a three-by-three grid of proton and carbon transmitter
% offsets, followed by the chemical shift response of the HADES pulse:
% the calculations of Figure 3 (bottom) and Figure 4A in Lindale,
% Sarkar, and Reif, arXiv:2612.01801v1. The ensemble has 129,600 members
% (Table 1), of which one HADES objective uses 800.
%
% Spinach LBFGS-GRAPE replaces the SIMPSON CG-GRAPE of the paper. Both
% curves show the transfer on the same fixed monitor set: the central
% shift pair, all crystallites and rotor phases, and half of the outer
% coil layer. HADES evaluates it during the fit; the pulses of all LBFGS
% gradient evaluations, rejected line search trials included, are scored
% on it afterwards, off the clock. The powder and RF tables, and the
% differences from the deposited SPINFORGE model, are in data/README.md.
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

% Reverse passive PAS angles and convert positive shift Hz to Spinach ppm
for n=1:4

    % Traceless shift tensor relative to the on-resonance transmitter
    eta=csa(n,2);
    scale=-2*pi*freq(n)*1e6/(sys.magnet*spin(sys.isotopes{n}));
    inter.zeeman.eigs{n}=scale*csa(n,1)*[-(1+eta)/2 -(1-eta)/2 1];
    inter.zeeman.euler{n}=-deg2rad(csa(n,5:-1:3));

end

% Input the full symmetric pair coupling tensors in Hz
inter.coupling.matrix=cell(4);
for n=1:size(dd,1)

    % Put the axial tensor into the molecular frame
    R=euler2dcm(-deg2rad(dd(n,6:-1:4)));
    inter.coupling.matrix{dd(n,1),dd(n,2)}=dd(n,3)*R*diag([-1 -1 2])*R';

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

% Rotor phases on the RF grid, including the final endpoint
dt=0.5e-6;
duration=120e-6;
rate=100e3;
times=(0:round(duration/dt))*dt;
nticks=round(1/(rate*dt));
ticks=2*pi*(0:(nticks-1))/nticks;
nodes=1+mod(0:(numel(times)-1),nticks);
phases=deg2rad([0 120 240]);
nphase=numel(phases);
ncoil=numel(coil_weights);

% Native rotating-frame Hamiltonians at each molecular orientation and rotor phase
[H,Q]=hamiltonian(spin_system);
tilt=euler2dcm(0,-acos(1/sqrt(3)),0);
control.drifts=cell(1,size(powder,1)*nphase);
for n=1:size(powder,1)

    % Convert the tabulated passive crystallite frame to active ZYZ
    R=euler2dcm(-deg2rad(powder(n,3:-1:1)));
    for j=1:nphase

        % Build one rotor period and tile it across the pulse
        stack=cell(1,nticks);
        for k=1:nticks
            angles=dcm2euler(tilt*euler2dcm(0,0,phases(j)+ticks(k))*R);
            stack{k}=full(H+orientation(Q,angles));
        end
        control.drifts{j+nphase*(n-1)}=stack(nodes);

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
        field{k}=-(fits{k}(:,1).*sin(phases(j)+ticks(nodes)+fits{k}(:,2))+fits{k}(:,3));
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
control.hades_step=0.01*norm(guess_hz(:));

% Compile the HADES problem and its fixed monitor
hades=optimcon(spin_system,control);
weights=hades.control.ens_weights;
check_weights=weights.*hades.control.hades_check;
batch=(weights>0)&(hades.control.hades_groups==1);
fprintf('Full ensemble: %d cases; one HADES batch: %d; monitor: %d.\n',...
        nnz(weights),nnz(batch),nnz(check_weights));

% Run HADES, recording every monitor evaluation against the wall clock
hades_trace=zeros(0,2);
fit_clock=tic;
[hades_hz,hades_data]=fmaxnewton(hades,@record_check,guess_hz);

% The starting pulse exists at time zero, its score is measured later
hades_trace(1,1)=0;

% Same starting pulse for LBFGS, in well-scaled coordinates
control=rmfield(control,{'hades_groups','hades_check','hades_sigma',...
                         'hades_step','hades_length'});
scale_hz=1e5;
control.pwr_levels=2*pi*scale_hz;
control.method='lbfgs';
control.max_iter=8;
lbfgs=optimcon(spin_system,control);

% Run LBFGS, keeping the time and the pulse of every gradient evaluation
pulses={};
stamps=[];
fit_clock=tic;
lbfgs_hz=scale_hz*fmaxnewton(lbfgs,@record_trial,guess_hz/scale_hz);

% Score those pulses on the HADES monitor after the clock has stopped
monitor=hades;
monitor.control.ens_weights=check_weights;
lbfgs_trace=zeros(numel(pulses)+1,2);
lbfgs_trace(1,:)=hades_trace(1,:);
for n=1:numel(pulses)
    [~,value]=grape_xy(pulses{n},monitor);
    lbfgs_trace(n+1,:)=[stamps(n) value(1)];
end

% Report both final pulses on the complete physical ensemble
[~,value]=grape_xy(lbfgs_hz/scale_hz,lbfgs);
fprintf('Final full-ensemble transfer: HADES %.4f%%, LBFGS %.4f%%.\n',...
        100*hades_data.fx_sep_pen(1),100*value(1));

% Plot the monitor transfer against wall time for each optimiser
kfigure();
plot(hades_trace(:,1)/3600,100*hades_trace(:,2),'.-');
hold on;
plot(lbfgs_trace(:,1)/3600,100*lbfgs_trace(:,2),'.-');
kxlabel('Optimisation wall time, hours');
kylabel('Monitor transfer efficiency (percent)');
klegend({'HADES','LBFGS-GRAPE'},'Location','best');
kgrid();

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

    % HADES objective that also records the monitor trace
    function [traj,fid]=record_check(w,system)

        % Forward-only GRAPE on the support chosen by the optimiser
        [traj,fid]=grape_xy(w,system);

        % Only monitor evaluations contribute a trace point
        if isequal(system.control.ens_weights,check_weights)
            hades_trace(end+1,:)=[toc(fit_clock) fid(1)];
        end

    end

    % LBFGS objective that also keeps its gradient evaluations
    function [traj,fid,grad]=record_trial(w,system)

        % Preserve the derivative order requested by the optimiser
        if nargout>2

            % Differentiate, then keep the time and the physical pulse
            [traj,fid,grad]=grape_xy(w,system);
            stamps(end+1)=toc(fit_clock);
            pulses{end+1}=scale_hz*w;

        else

            % Score the trial without derivatives
            [traj,fid]=grape_xy(w,system);

        end

    end

end


