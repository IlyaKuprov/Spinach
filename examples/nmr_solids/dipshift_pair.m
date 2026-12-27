% DIPSHIFT echoes from a 1H–13C pair at 6 kHz MAS. Compare
% finite X,Y blocks at 100 kHz RF with their matched ideal limit
% and with the distinct X-only ideal schedule. A stronger X-only
% curve illustrates the effect of changing the dipolar coupling.
%
% Calculation time: about 80 seconds on 64 CPU workers with a warm pool.
%
% talos@spindynamics.org

function dipshift_pair()

% Pair specification
sys.magnet=2*pi*400e6/spin('1H');
sys.isotopes={'1H','13C'};

% Parallel workers
sys.parallel={'processes',8};

% Orient the dipolar principal axis
R=euler2dcm(deg2rad([95.07 34.54 -90.63]));
dip_tensor=R*diag([-1 -1 2])*R';

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% DIPSHIFT channels and rotor parameters
parameters.spins=sys.isotopes;
parameters.rate=6000;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.max_rank=12;

% Pulse displacements over half a rotor period
parameters.time_shift=linspace(0,0.5/parameters.rate,17);

% Specify the three matched-coupling schedules and the stronger X-only case
coupling=[-10000 -10000 -10000 -23000];
width=[5e-6 0 0 0];
xy_block=[true true false false];
powder_rank=[11 11 11 35];

% Preallocate the echo curves
curves=complex(zeros(numel(coupling),numel(parameters.time_shift)));

% Loop over the coupling and pulse settings
for n=1:numel(coupling)

    % Update the system only when the physical coupling changes
    if (n==1)||(coupling(n)~=coupling(n-1))

        % Scale the dipolar coupling tensor
        inter.coupling.matrix=cell(2,2);
        inter.coupling.matrix{1,2}=coupling(n)*dip_tensor;

        % Spinach housekeeping
        spin_system=create(sys,inter);
        spin_system=basis(spin_system,bas);

        % Carbon preparation and detection states
        parameters.rho0=state(spin_system,'Lx','13C');
        parameters.coil=coil_state(spin_system,'L+','13C');

    end

    % Select the pulses and refine the powder grid for the stronger coupling
    parameters.pulse_width=width(n);
    parameters.xy_block=xy_block(n);
    parameters.grid=sprintf('leb_2ang_rank_%d',powder_rank(n));

    % Propagate the DIPSHIFT echo
    signal=singlerot(spin_system,@dipshift,parameters,'nmr');

    % Scale by the prepared carbon overlap, not by the echo
    curves(n,:)=signal/(parameters.coil'*parameters.rho0);

end

% Plot the signed echo against fractional rotor displacement
kfigure();
plot(parameters.rate*parameters.time_shift,real(curves));
kxlabel('Pulse displacement, rotor periods');
kylabel('Signed echo / initial overlap');
klegend({'Finite X,Y, -10 kHz','Ideal X,Y, -10 kHz',...
         'Ideal X-only, -10 kHz','Ideal X-only, -23 kHz'});
kgrid; xlim tight;

end

