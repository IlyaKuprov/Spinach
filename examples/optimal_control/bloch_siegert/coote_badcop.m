% BADCOP selective carbon decoupling after Coote et al.
% (https://doi.org/10.1038/s41467-018-05400-4, Table 1 and Fig. 2).
% Invert CO and selected C-beta bands while C-alpha evolves
% for 910 us. BADCOP3 sacrifices the glycine region.
% The pulse acts on off-resonance spins through ordinary
% rotating-frame propagation without a separate counter-rotating
% correction. The pulses are reoptimised, not published shapes.
%
% Calculation time: minutes
%
% aditya.dev@weizmann.ac.il
% ilya.kuprov@weizmann.ac.il

function coote_badcop()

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
alpha_scale=0.91;
pulse_dur=1e-3;
co_ppm=linspace(165,185,30);
co_hz=ppm2hz(co_ppm-carrier_ppm,sys.magnet,'13C');

% Build all three variants from Table 1
variants={...
    struct('name','BADCOP1','rf_hz',5.94e3,'cb_inv_ppm',[5  37],'cb_prs',false),...
    struct('name','BADCOP2','rf_hz',4.87e3,'cb_inv_ppm',[28 35],'cb_prs',true),...
    struct('name','BADCOP3','rf_hz',7.22e3,'cb_inv_ppm',[10 45],'cb_prs',true)};

% Get the figure going
kfigure; scale_figure([1.75 1.5]);


% Design and evaluate each variant
for k=1:numel(variants)

    % BADCOP3 retains C-alpha evolution only above the inversion band
    if k==3
        ca_ppm=linspace(47,72,100);
    else
        ca_ppm=linspace(40,72,100);
    end
    ca_hz=ppm2hz(ca_ppm-carrier_ppm,sys.magnet,'13C');

    % Build the CB inversion grid
    cb_inv_ppm=linspace(variants{k}.cb_inv_ppm(1),...
                        variants{k}.cb_inv_ppm(2),60);
    cb_inv_hz=ppm2hz(cb_inv_ppm-carrier_ppm,sys.magnet,'13C');

    % Leave transition regions between inversion and preservation
    if variants{k}.cb_prs
        cb_prs_ppm=linspace(5,80,80);
        mask=(cb_prs_ppm<variants{k}.cb_inv_ppm(1)-2)|...
             (cb_prs_ppm>variants{k}.cb_inv_ppm(2)+2);
        cb_prs_hz=ppm2hz(cb_prs_ppm(mask)-carrier_ppm,sys.magnet,'13C');
    else
        cb_prs_hz=[];
    end

    % Assemble full offset list
    all_hz=[ca_hz co_hz cb_inv_hz cb_prs_hz];

    % Build correlated state-to-state targets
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
    for n=1:numel(cb_inv_hz)
        idx=numel(ca_hz)+numel(co_hz)+n;
        rho_init{idx}=Iz;
        rho_targ{idx}=-Iz;
    end
    for n=1:numel(cb_prs_hz)
        idx=numel(ca_hz)+numel(co_hz)+numel(cb_inv_hz)+n;
        rho_init{idx}=Iz;
        rho_targ{idx}=Iz;
    end

    % Set up optimal control problem
    control.isotopes={'13C'};
    control.channels=[1; 1];
    control.drifts={{D}};
    control.operators={Lx,Ly};
    control.rho_init=rho_init;
    control.rho_targ=rho_targ;
    control.pwr_levels=2*pi*variants{k}.rf_hz;
    control.pulse_dt=(pulse_dur/200)*ones(1,200);
    control.offsets={all_hz};
    control.off_ops={-Lz};
    control.method='rbfgs';
    control.max_iter=1200;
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
    subplot(3,2,2*k-1);
    plot(eval_ppm,mz); kgrid;
    set(gca,'XDir','reverse'); ylim padded;
    kxlabel('Carbon chemical shift (ppm)'); kylabel('Final Mz');
    ktitle(variants{k}.name);
    subplot(3,2,2*k);
    plot(ca_ppm,phase_err); kgrid;
    set(gca,'XDir','reverse'); ylim padded;
    kxlabel('C-alpha chemical shift (ppm)'); kylabel('Phase error (degrees)');
    klegend({'Initial Ix','Initial Iy'}); drawnow();

end

end

