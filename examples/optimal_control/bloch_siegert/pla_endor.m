% Electron-controlled inversion of the 31P nucleus of a phosphorus donor in
% silicon (https://doi.org/10.1038/nature12011) at 1.0 Tesla. The nuclear
% control field also shifts the resonance frequency of the electron, whose
% phase must survive the pulse. The script compares GRAPE pulses optimised
% with and without Bloch-Siegert and Ramsey shifts, starting from the same
% random initial guesses.
%
% Fidelities come from time-ordered laboratory frame propagation with full
% isotropic hyperfine coupling. That coupling makes the nuclear transition
% nutate faster by a factor of eta, and the field at a given nutation fre-
% quency is weaker by the same factor. The electron magnetogyric ratio is
% therefore divided by eta when Ramsey shifts are computed.
%
% Calculation time: hours.
%
% aditya.dev@weizmann.ac.il
% alexey.bogdanov@weizmann.ac.il
% ilya.kuprov@weizmann.ac.il

function pla_endor()

% Magnetic field and hyperfine-coupled electron-nuclear pair
sys.magnet=1.0;
sys.isotopes={'E','31P'};
inter.coupling.scalar={0, 114.3e6; 0, 0};

% Basis set
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Spin operators
Sx=full(operator(spin_system,'Lx','E'));
Sz=full(operator(spin_system,'Lz','E'));
Ix=full(operator(spin_system,'Lx','31P'));
Iy=full(operator(spin_system,'Ly','31P'));
Iz=full(operator(spin_system,'Lz','31P'));

% Laboratory frame drift with full isotropic hyperfine coupling
H=full(hamiltonian(assume(spin_system,'labframe')));

% Eigensystem in the up-up, up-down, down-up, down-down order
[V,E]=eig(H,'vector');
[~,idx]=max(abs(V),[],2);
V=V(:,idx); E=E(idx);
V=V*diag(exp(-1i*angle(diag(V))));

% Eigenframe drift, control, and offset operators
H=diag(E); Z=V'*Iz*V;
C=V'*(Ix+(spin('E')/spin('31P'))*Sx)*V;

% Carrier at the nuclear transition of the lower electron state
carrier_frq=E(3)-E(4);
carrier_per=2*pi/abs(carrier_frq);

% Rotating frame Hamiltonian and the drift left in that frame
H_rot=(E(1)+E(2))*Sz+carrier_frq*Iz; D=H-H_rot;

% Hyperfine enhancement of the nuclear nutation frequency
eta=2*real(C(4,3));
spin_system.inter.gammas(1)=spin_system.inter.gammas(1)/eta;

% Electron in a superposition state, nucleus in an eigenstate
rho_init=0.5*Sx-0.5*Iz-Sx*Iz;
rho_init=rho_init/norm(rho_init,'fro');

% Ensemble of power multipliers and resonance offsets, Hz
pwr_mult=linspace(0.9,1.1,5);
offsets=linspace(-500,500,5);

% Optimal control settings
control.isotopes={'31P'};
control.channels=[1; 1];
control.drifts={{D}};
control.operators={Ix,Iy};
control.off_ops={Iz};
control.offsets={offsets};
control.rho_init={rho_init};
control.method='rbfgs';
control.max_iter=200;
control.tol_x=1e-4;
control.tol_g=1e-4;
control.penalties={'SNSA'};
control.p_weights=10;
control.l_bound=-1;
control.u_bound=1;
control.plotting={};

% Nuclear nutation frequencies, Hz
nut_frq=1e3*(5:2.5:30);

% Random initial guesses
n_slices=40; n_guesses=20; rng(42,'twister');
guesses=0.2*randn(2,n_slices,n_guesses);

% Preallocate the results
infid_a=zeros(numel(nut_frq),n_guesses);
infid_b=zeros(numel(nut_frq),n_guesses);

% Loop over nutation frequencies and initial guesses
parfor m=1:numel(infid_a)

    % Nutation frequency and guess indices
    [n,k]=ind2sub([numel(nut_frq) n_guesses],m);

    % Duration of four inversion pulses, whole carrier periods per slice
    n_periods=round(2/(nut_frq(n)*n_slices*carrier_per));
    slice_dur=n_periods*carrier_per; pulse_dur=n_slices*slice_dur;

    % Target state: ideal inversion with the electron in the lower state
    P=expm(-1i*(D*pulse_dur+pi*Ix)); rho_targ=P*rho_init*P';

    % Pulse timing, power levels, and target state
    settings=control; settings.rho_targ={rho_targ};
    settings.pulse_dt=slice_dur*ones(1,n_slices);
    settings.pwr_levels=2*pi*nut_frq(n)*pwr_mult;

    % BSS settings: off, on
    settings.bsiegert=false();
    setting_a=optimcon(spin_system,settings);
    settings.bsiegert=true();
    setting_b=optimcon(spin_system,settings);

    % Optimisation with and without BSS
    pulse_a=fmaxnewton(setting_a,@grape_xy,guesses(:,:,k)); %#ok<PFBNS>
    pulse_b=fmaxnewton(setting_b,@grape_xy,guesses(:,:,k));

    % Laboratory frame target state and control field amplitude
    P=expm(-1i*H_rot*pulse_dur); rho_targ=P*rho_targ*P';
    ampl=2*pi*nut_frq(n)/eta;

    % Laboratory frame infidelities
    infid_a(m)=1-lab_fid(H,C,Z,carrier_frq,ampl*pulse_a,n_periods,...
                         pwr_mult,offsets,rho_init,rho_targ);
    infid_b(m)=1-lab_fid(H,C,Z,carrier_frq,ampl*pulse_b,n_periods,...
                         pwr_mult,offsets,rho_init,rho_targ);

end

% Plotting
kfigure(); scale_figure([1.0 0.75]); hold on;
lines_a=plot(nut_frq/1e3,infid_a,'SeriesIndex',1); 
lines_b=plot(nut_frq/1e3,infid_b,'SeriesIndex',2);
set(gca,'YScale','log'); axis tight; ylim padded; kgrid;
kxlabel('$^{31}$P nutation frequency, kHz'); kylabel('infidelity');
klegend([lines_a(1) lines_b(1)],{'GRAPE','GRAPE + BSS'},'Location','East');

% Export
savefig(gcf,'pla_endor');
pdf_and_png('pla_endor');

end

% Ensemble average fidelity from laboratory frame propagation
function fid=lab_fid(H,C,Z,carrier_frq,pulse,n_periods,...
                     pwr_mult,offsets,rho_init,rho_targ)

% Midpoints of 64 time steps per carrier period
n_steps=64; dt=2*pi/(abs(carrier_frq)*n_steps);
phase=carrier_frq*dt*((1:n_steps)-0.5);

% Loop over the ensemble
fid=zeros(numel(pwr_mult),numel(offsets));
for n=1:numel(pwr_mult)

    % Loop over resonance offsets
    for k=1:numel(offsets)

        % Loop over pulse slices
        P=eye(4);
        for m=1:size(pulse,2)

            % Linearly polarised carrier wave
            wave=2*pwr_mult(n)*(pulse(1,m)*cos(phase)-pulse(2,m)*sin(phase));

            % Propagator across one carrier period
            P_per=eye(4);
            for q=1:n_steps
                P_per=expm(-1i*(H+2*pi*offsets(k)*Z+wave(q)*C)*dt)*P_per;
            end

            % Propagator across the slice
            P=P_per^n_periods*P;

        end

        % Overlap with the target state
        fid(n,k)=real(trace(rho_targ'*P*rho_init*P'));

    end

end

% Ensemble average
fid=mean(fid,'all');

end

