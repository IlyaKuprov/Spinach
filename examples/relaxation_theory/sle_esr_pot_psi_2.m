% Nitroxide ESR spectra with the director parallel and perpendicular
% to the field in a uniaxial potential with c(2,0)=2.
% The reference spectra are from the Freed group's frnmin5 program.
%
% Alexey Bogdanov
%
% <https://spindynamics.org/wiki/index.php?title=sle_esr_pot_psi_2.m>

function sle_esr_pot_psi_2()

% Nitroxide magnetic parameters and rotational diffusion rates
g_eigs=[2.00968 2.0064 2.0022];
a_gauss=[6.2 6.2 35.5];
diff_rates=[8.1e7 8.1e7];

% Lorentzian half-width at half-height of the line, Gauss
lw_hwhm=0.05;

% Orienting potential coefficients and director tilts
c20_values=[2 2];
psi_values=[0 90];

% Reference cases in sle_esr_nitroxide_pot_ref.mat
ref_idx=[4 5];

% Magnet induction and electron g-factors
sys.magnet=0.3300;
g_iso=mean(g_eigs);
free_g=2.0023193043622;

% Isotopes
sys.isotopes={'E','14N'};

% Zeeman interaction
inter.zeeman.eigs={g_eigs []};
inter.zeeman.euler={[0 0 0] []};

% Hyperfine coupling, Gauss to MHz conversion uses g_iso as in frnmin5
inter.coupling.eigs=cell(2);
inter.coupling.euler=cell(2);
inter.coupling.eigs{1,2}=1e6*gauss2mhz(a_gauss,g_iso);
inter.coupling.euler{1,2}=[0 0 0];

% Lorentzian line broadening
inter.relaxation={'lindblad'};
inter.rlx_keep='labframe';
inter.lind_r1_rates=[0 0];
inter.lind_r2_rates=[2*pi*1e6*gauss2mhz(lw_hwhm,g_iso) 0];
inter.equilibrium='zero';

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Enable zero track elimination
sys.enable={'zte'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Load the frnmin5 reference
load('sle_esr_nitroxide_pot_ref.mat','ref','field_axis','centre_field');

% Field axis of the reference converted into a frequency sweep
larmor_e=abs(spin('E'))*sys.magnet/(2*pi);
hz_per_gauss=1e6*gauss2mhz(1,g_iso);
centre_freq=-(g_iso-free_g)/free_g*larmor_e;
sweep_freq=centre_freq+(field_axis([1 end])-centre_field)*hz_per_gauss;

% SLE parameters
parameters.max_rank=8;
parameters.rho0=state(spin_system,'L+','E');
parameters.coil=coil_state(spin_system,'L+','E');
parameters.spins={'E'};
parameters.sweep=sweep_freq';
parameters.npoints=numel(field_axis);

% Preallocate the spectra
spc_sle=zeros(numel(field_axis),numel(ref_idx));
spc_ref=zeros(numel(field_axis),numel(ref_idx));

% Simulate each reference spectrum
for n=1:numel(ref_idx)

    % Match the potential, tilt and diffusion rate
    ref_case=ref{ref_idx(n)};
    if (ref_case.c20~=c20_values(n))||(ref_case.psi_deg~=psi_values(n))||...
       (ref_case.rate~=diff_rates(n))
        error('reference case does not match the specification.');
    end

    % Orienting potential with the director at the angle psi to the field
    parameters.potential={struct('L',2,'K',0,'c',c20_values(n))};
    parameters.director_tilt=psi_values(n)*pi/180;
    parameters.tau_c=1/(6*diff_rates(n));

    % SLE simulation, derivative of the absorption with respect to the field
    spectrum=gridfree(spin_system,@slowpass,parameters,'esr');
    spectrum=fdvec(real(spectrum),5,1);

    % Normalise both spectra to their maximum absolute values
    spc_sle(:,n)=spectrum/max(abs(spectrum));
    spc_ref(:,n)=ref_case.spectrum/max(abs(ref_case.spectrum));

    % Report the disagreement
    disp(['sle_esr_pot_psi_2: ' ...
          ['c20=' num2str(c20_values(n)) ', psi=' num2str(psi_values(n)) ' deg'] ...
          ', max|SLE-frnmin5|/max=' ...
          num2str(max(abs(spc_sle(:,n)-spc_ref(:,n))),'%.2e')]);

end

% Plotting
kfigure();
for n=1:numel(ref_idx)

    % Overlay the peak-normalised derivatives
    subplot(2,numel(ref_idx),n); plot(field_axis,spc_ref(:,n),'k-',field_axis,spc_sle(:,n),'r--');
    kgrid; kxlabel('magnetic field, Gauss'); kylabel('d(absorption)/dB, normalised');
    ktitle(['c20=' num2str(c20_values(n)) ', psi=' num2str(psi_values(n)) ' deg']);
    klegend({'frnmin5','Spinach'},'Location','northeast');

    % Display the residual on the same field axis
    subplot(2,numel(ref_idx),numel(ref_idx)+n); plot(field_axis,spc_sle(:,n)-spc_ref(:,n),'b-');
    kgrid; kxlabel('magnetic field, Gauss'); kylabel('Spinach-frnmin5');

end

end

