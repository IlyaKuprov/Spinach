% Proton-detected residual dipolar splitting of a 1H–14N pair under
% MAS, comparing the coupled system with its dipole-free reference.
% System and acquisition parameters: DOI 10.1016/j.jmro.2026.100218.
%
% talos@spindynamics.org

function rds_proton()

% Field and isotopes
sys.magnet=2*pi*800e6/spin('1H');
sys.isotopes={'1H','14N'};

% Parallel pool
sys.parallel={'processes',64};

% Quadrupolar interaction
inter.coupling.matrix=cell(2);
inter.coupling.matrix{2,2}=eeqq2nqi(3e6,0.8,1,[0 0 0]);

% Exact spin-space basis set
bas.formalism='zeeman-liouv';
bas.approximation={'none'};

% MAS and powder grid
parameters.rate=50e3;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.max_rank=15;
parameters.grid='rep_2ang_800pts_sph';

% Acquisition parameters
parameters.npoints=4096;
parameters.zerofill=8192;
parameters.sweep=20e3;
parameters.spins={'1H'};
parameters.offset=0;
parameters.axis_units='Hz';

% Numerical rotating frames
parameters.rframes={{'1H',2},{'14N',2}};

% Compare the same acquisition with and without the signed dipolar coupling
dipole_hz=[-7000 0];

% Overlay the two spectra
kfigure();
hold on

% Loop over the dipolar couplings
for n=1:numel(dipole_hz)

    % Set the signed dipolar coupling
    inter.coupling.matrix{1,2}=dipole_hz(n)*diag([-1 -1 2]);

    % Spinach housekeeping
    spin_system=create(sys,inter);
    spin_system=basis(spin_system,bas);

    % Proton initial state and detection channel
    parameters.rho0=state(spin_system,'Lx',1);
    parameters.coil=coil_state(spin_system,'L+',1);

    % Acquire proton signal with numerical rotating frames retaining mixed terms
    fid=singlerot(spin_system,@acquire,parameters,'labframe');

    % Apply identical exponential apodisation to both signals
    fid=apodisation(spin_system,fid,{{'exp',15}});

    % Fourier transform
    spectrum=fftshift(fft(fid,parameters.zerofill));

    % Plot the real spectrum
    plot_1d(spin_system,real(spectrum),parameters);

end

% Label the coupled and dipole-free spectra
klegend({'Dipole on','Dipole off'},'Location','Best');

end


