% Slow-motion field-swept ESR spectra of a nitroxide radical in an orienting
% potential, computed with gridfree() and slowpass() and compared with the
% frnmin5 Fortran program (Freed group). The potential in the molecular
% frame is
%
%         u(Omega)/kT=-sum[c(L,K)*D(L,0,K)(Omega)]
%
% where the molecular Z axis is the nitroxide pi orbital axis, positive c20
% orients it along the director, and the director makes the angle psi with
% the magnetic field (parameters.potential and parameters.director_tilt of
% gridfree). Isotropic rotational diffusion, g=[2.00968 2.0064 2.0022],
% 14N hyperfine A=[6.2 6.2 35.5] Gauss (converted to MHz with g_iso, as
% frnmin5 does), 0.05 Gauss Lorentzian half-width (frnmin5 w=0.05, Spinach
% R2=0.05 Gauss expressed in rad/s with g_iso), centre field 3300 Gauss,
% magnetic field window of 100 Gauss, and the 14N nuclear Zeeman interaction,
% which both programs include. frnmin5 spectra, converged in the basis
% truncation, are stored in sle_esr_nitroxide_pot_ref.mat.
%
% This example has psi=45 degrees and two cases: a rank 2 potential with an
% orthorhombic K=2 term, c20=1 and c22=0.8 (rate 8.1e7 1/s), and the slower
% motion of rate 1e7 1/s with c20=1.
%
% Syntax: sle_esr_pot_psi_3() from examples/relaxation_theory
%
% Calculation time: about 1.5 minutes with a 59-worker pool (rank 8, two cases,
% including the pool start)
%
% Alexey Bogdanov
%
% <https://spindynamics.org/wiki/index.php?title=sle_esr_pot_psi_3.m>

function sle_esr_pot_psi_3()

% Nitroxide magnetic parameters and rotational diffusion rates
g_eigs=[2.00968 2.0064 2.0022];
a_gauss=[6.2 6.2 35.5];
diff_rates=[8.1e7 1e7];

% Lorentzian half-width at half-height of the line, Gauss
lw_hwhm=0.05;

% Orienting potential coefficients and director tilts
c20_values=[1 1];
c22_values=[0.8 0];
psi_values=[45 45];

% Reference cases in sle_esr_nitroxide_pot_ref.mat
ref_idx=[6 7];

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

% Loop over the cases
for n=1:numel(ref_idx)

    % Check that the reference was computed for the same case
    ref_case=ref{ref_idx(n)};
    if (ref_case.c20~=c20_values(n))||(ref_case.psi_deg~=psi_values(n))||...
       (ref_case.c22~=c22_values(n))||...
       (ref_case.rate~=diff_rates(n))
        error('reference case does not match the specification.');
    end

    % Orienting potential with the director at the angle psi to the field
    parameters.potential={struct('L',2,'K',0,'c',c20_values(n)),...
                          struct('L',2,'K',2,'c',c22_values(n))};
    parameters.director_tilt=psi_values(n)*pi/180;
    parameters.tau_c=1/(6*diff_rates(n));

    % SLE simulation, derivative of the absorption with respect to the field
    spectrum=gridfree(spin_system,@slowpass,parameters,'esr');
    spectrum=fdvec(real(spectrum),5,1);

    % Normalise both spectra to their maximum absolute values
    spc_sle(:,n)=spectrum/max(abs(spectrum));
    spc_ref(:,n)=ref_case.spectrum/max(abs(ref_case.spectrum));

    % Report the disagreement
    disp(['sle_esr_pot_psi_3: ' ['c20=' num2str(c20_values(n)) ', c22=' num2str(c22_values(n)) ', R=' num2str(diff_rates(n),'%.1e') ' 1/s'] ', max|SLE-frnmin5|/max=' ...
          num2str(max(abs(spc_sle(:,n)-spc_ref(:,n))),'%.2e')]);

end

% Plotting
kfigure();
for n=1:numel(ref_idx)

    % Overlay the peak-normalised derivatives
    subplot(2,numel(ref_idx),n); plot(field_axis,spc_ref(:,n),'k-',field_axis,spc_sle(:,n),'r--');
    kgrid; kxlabel('magnetic field, Gauss'); kylabel('d(absorption)/dB, normalised');
    ktitle(['c20=' num2str(c20_values(n)) ', c22=' num2str(c22_values(n)) ', R=' num2str(diff_rates(n),'%.1e') ' 1/s']); klegend({'frnmin5','Spinach'},'Location','northeast');

    % Display the residual on the same field axis
    subplot(2,numel(ref_idx),numel(ref_idx)+n); plot(field_axis,spc_sle(:,n)-spc_ref(:,n),'b-');
    kgrid; kxlabel('magnetic field, Gauss'); kylabel('Spinach-frnmin5');

end

end

