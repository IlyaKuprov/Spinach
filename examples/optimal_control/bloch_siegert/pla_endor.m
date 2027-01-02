% Electron-controlled inversion of the 31P nucleus of a phosphorus donor in
% silicon (https://doi.org/10.1038/nature12011) at 1.0 Tesla, calculated in
% the electron rotating frame. The nuclear control field also shifts the
% resonance frequency of the electron, whose phase must survive the pulse.
% GRAPE pulses optimised with and without Bloch-Siegert and Ramsey shifts,
% starting from the same random initial guesses, are compared for a system
% where the shifts are present.
%
% Hyperfine coupling makes the nuclear transition nutate faster by a factor
% of eta, and the field at a given nutation frequency is weaker by the same
% factor. The electron magnetogyric ratio is therefore divided by eta when
% Ramsey shifts are computed.
%
% Calculation time: hours.
%
% aditya.dev@weizmann.ac.il
% alexey.bogdanov@weizmann.ac.il
% ilya.kuprov@weizmann.ac.il

function pla_endor()

% Magnetic field and isotopes
sys.magnet=1.0;
sys.isotopes={'E','31P'};

% Electron g-factor and hyperfine coupling
inter.zeeman.scalar={1.9985, 0};
inter.coupling.scalar={0, 114.3e6; 0, 0};

% Basis set
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Nuclear control operators
Lx=operator(spin_system,'Lx','31P');
Ly=operator(spin_system,'Ly','31P');
Lz=operator(spin_system,'Lz','31P');

% Nuclear frequencies: bare, and with the electron in the lower state
larmor_frq=spin_system.inter.basefrqs(2)/(2*pi);
trans_frq=larmor_frq-inter.coupling.scalar{1,2}/2;

% Electron rotating frame Hamiltonian, 31P transmitter on resonance
H=hamiltonian(assume(spin_system,'esr'));
parameters.spins={'31P'}; parameters.offset=-trans_frq;
H=frqoffset(spin_system,H,parameters);

% Hyperfine enhancement of the nuclear nutation frequency
eta=trans_frq/larmor_frq;
spin_system.inter.gammas(1)=spin_system.inter.gammas(1)/eta;

% Electron in a superposition state, nucleus in an eigenstate
rho_init=state(spin_system,'Lx','E')-state(spin_system,'Lz','31P')...
        -2*state(spin_system,{'Lx','Lz'},{1,2});
rho_init=rho_init/norm(rho_init,'fro');

% Optimal control settings
control.isotopes={'31P'};
control.channels=[1; 1];
control.drifts={{H}};
control.operators={Lx,Ly};
control.off_ops={Lz};
control.offsets={linspace(-500,500,5)};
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

    % Duration of four inversion pulses, power levels
    settings=control; pulse_dur=2/nut_frq(n);
    settings.pulse_dt=(pulse_dur/n_slices)*ones(1,n_slices);
    settings.pwr_levels=2*pi*nut_frq(n)*linspace(0.9,1.1,5);

    % Target state: ideal inversion with the electron in the lower state
    rho_targ=step(spin_system,H+(pi/pulse_dur)*Lx,rho_init,pulse_dur);
    settings.rho_targ={rho_targ};

    % BSS settings: off, on
    settings.bsiegert=false();
    setting_a=optimcon(spin_system,settings);
    settings.bsiegert=true();
    setting_b=optimcon(spin_system,settings);

    % Optimisation with and without BSS
    pulse_a=fmaxnewton(setting_a,@grape_xy,guesses(:,:,k)); %#ok<PFBNS>
    pulse_b=fmaxnewton(setting_b,@grape_xy,guesses(:,:,k));

    % Infidelities for a system with BSS
    [~,fid]=ensemble(pulse_a,setting_b); infid_a(m)=1-fid;
    [~,fid]=ensemble(pulse_b,setting_b); infid_b(m)=1-fid;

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

