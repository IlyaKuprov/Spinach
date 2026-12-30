% GOODCOP carbonyl decoupling after Coote et al.
% (https://doi.org/10.1038/s41467-018-05400-4, Table 1).
% Invert CO while C-alpha evolves for 135 us.
% The pulse acts on off-resonance spins through ordinary
% rotating-frame propagation without a separate counter-rotating
% correction. The pulses are reoptimised, not published shapes.
%
% Calculation time: minutes
%
% aditya.dev@weizmann.ac.il

function coote_goodcop()

% Magnetic field
sys.magnet=18.8;

% Single-spin carbon model
sys.isotopes={'13C'};
inter.zeeman.scalar={0.0};

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Get relevant operators
Lx=operator(spin_system,'Lx','13C');
Ly=operator(spin_system,'Ly','13C');
Lz=operator(spin_system,'Lz','13C');

% Get and normalise relevant states
Ix=state(spin_system,'Lx','13C'); Ix=Ix/norm(Ix,2);
Iy=state(spin_system,'Ly','13C'); Iy=Iy/norm(Iy,2);
Iz=state(spin_system,'Lz','13C'); Iz=Iz/norm(Iz,2);

% Drift Hamiltonian
D=hamiltonian(assume(spin_system,'nmr'));

% Paper parameters
carrier_ppm=53.2;
alpha_scale=0.90;
pulse_dur=150e-6;
max_rf_hz=15e3;

% Offset grids from the paper
ca_ppm=linspace(35,75,100);
co_ppm=linspace(165,185,30);

% Convert to offset frequencies
ca_hz=ppm2hz(ca_ppm-carrier_ppm,sys.magnet,'13C');
co_hz=ppm2hz(co_ppm-carrier_ppm,sys.magnet,'13C');
all_hz=[ca_hz co_hz];

% Build state pairs correlated to offset ensemble
rho_init=cell(1,numel(all_hz));
rho_targ=cell(1,numel(all_hz));
for n=1:numel(ca_hz)
    if mod(n,2)==1
        rho_init{n}=Ix;
    else
        rho_init{n}=Iy;
    end
    rho_targ{n}=step(spin_system,-2*pi*ca_hz(n)*Lz,rho_init{n},alpha_scale*pulse_dur);
end
for n=1:numel(co_hz)
    idx=numel(ca_hz)+n;
    rho_init{idx}=Iz;
    rho_targ{idx}=-Iz;
end

% Set up optimal control problem
control.isotopes={'13C'};           
control.channels=[1; 1];              
control.drifts={{D}};
control.operators={Lx,Ly};
control.rho_init=rho_init;
control.rho_targ=rho_targ;
control.pwr_levels=2*pi*max_rf_hz;
control.pulse_dt=(pulse_dur/75)*ones(1,75);
control.offsets={all_hz};
control.off_ops={-Lz};
control.method='rbfgs';
control.max_iter=300;
control.penalties={'none'};
control.p_weights=0;
control.tol_g=1e-4;
control.ens_corrs={'rho_ens'};
control.plotting={};

% Bound the resultant RF amplitude during optimisation and replay
peak=control.pwr_levels;
control.distortion={@(w)amp_tanh(w,peak)};
ss=optimcon(spin_system,control);
guess=randn(2,numel(control.pulse_dt))/8;
pulse=fmaxnewton(ss,@grape_xy,guess);
pulse=amp_tanh(peak*pulse,peak);
pulse=mat2cell(pulse,[1 1]);
pulse_dt=control.pulse_dt;

% Check longitudinal inversion across the carbon spectrum
eval_ppm=linspace(0,200,1001);
eval_hz=ppm2hz(eval_ppm-carrier_ppm,sys.magnet,'13C');
mz=zeros(size(eval_hz));
parfor n=1:numel(eval_hz)

    % Apply the nuclear chemical shift
    Hn=D-2*pi*eval_hz(n)*Lz;
    rho=shaped_pulse_xy(ss,Hn,{Lx,Ly},pulse,pulse_dt,Iz,'expv-pwc');
    mz(n)=real(Iz'*rho);

end

% Compare both transverse inputs with contracted free evolution
phase_err=zeros(2,numel(ca_hz));
parfor n=1:numel(ca_hz)

    % Unwind the desired phase before reading out the residual
    Hn=D-2*pi*ca_hz(n)*Lz;
    rho=shaped_pulse_xy(ss,Hn,{Lx,Ly},pulse,pulse_dt,[Ix Iy],'expv-pwc');
    rho=step(ss,-Hn,rho,alpha_scale*pulse_dur);
    xy=(Ix'+1i*Iy')*rho;
    phase_err(:,n)=rad2deg(angle([xy(1); -1i*xy(2)]));

end

% Display inversion and phase error separately
kfigure(); scale_figure([1.5 1.0]);
subplot(1,2,1);
plot(eval_ppm,mz); kgrid;
set(gca,'XDir','reverse'); ylim padded;
kxlabel('Carbon chemical shift (ppm)'); kylabel('Final Mz');
ktitle('GOODCOP');
subplot(1,2,2);
plot(ca_ppm,phase_err); kgrid;
set(gca,'XDir','reverse'); ylim padded;
kxlabel('C-alpha chemical shift (ppm)'); kylabel('Phase error (degrees)');
klegend({'Initial Ix','Initial Iy'}); drawnow();

end

