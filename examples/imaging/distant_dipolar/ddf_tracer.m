% Heteronuclear tracer in the dipolar field of a proton grating. The
% synthetic initial proton longitudinal density varies along Z; the
% carbon polarisation is uniform. Both species have transverse moments
% in their own frames. Compare the raw phases at the high-density end
% of the grating for passive and magnetically active carbon. Transport
% reflects at box faces while the field is periodic with needle mean.
%
% talos@spindynamics.org

function ddf_tracer()

% Specify two uncoupled molecular species with equal reference populations
sys.magnet=1;
sys.isotopes={'1H','13C'};
inter.chem.parts={1,2};
inter.chem.concs=[1 1];
bas.formalism='sphten-liouv';
bas.approximation={'none','none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Set the two rotating frames and the Cartesian grid
parameters.spins=sys.isotopes;
parameters.offset=[0 0];
parameters.groups={1,2};
parameters.frames=[1 2];
parameters.npts=[10 10 10];
parameters.dims=[1 1 0.15]*1e-3;
parameters.deriv={'faces','reflecting'};
parameters.diff=[2e-9 7e-10];
parameters.mask=true(parameters.npts);
spacing=parameters.dims./parameters.npts;
symbol=ddf_periodic(parameters.npts,spacing,0);
parameters.field=@(m)ddf_cartesian(m,parameters.npts,symbol);

% Prepare the grating and detect one face with a uniform receiver phase
grating=1+0.5*cos(pi*((1:parameters.npts(3))-0.5)/parameters.npts(3));
parameters.rho0_ph={repmat(reshape(grating,1,1,[]),[parameters.npts(1:2) 1]),ones(parameters.npts)};
receiver=zeros(parameters.npts);
receiver(:,:,1)=1/prod(parameters.npts(1:2));
parameters.coil_ph={receiver};
parameters.rlx_ph={};
parameters.rlx_op={};

% Calibrate source densities against unit longitudinal polarisation
parameters.rho_ref=coil_state(spin_system,'Lz','all');
for q=1:2

    parameters.rho0_st{q}=coil_state(spin_system,'Lz',q)+coil_state(spin_system,'Lx',q);

end

% Sample the free induction at fixed receiver phase every 5 ms
parameters.duration=[0;0.005*ones(8,1)];
parameters.acquire=true(9,1);
parameters.steps=2*ones(9,1);
parameters.rf=zeros(9,2);
parameters.gradient=zeros(9,3);

% Compare reciprocal phase accumulation on each receiver independently
kfigure();
for q=1:2

    parameters.coil_st={coil_state(spin_system,'L+',q)};
    subplot(1,2,q);
    hold on;
    for carbon=[0 0.03]

        parameters.magnetisation=[0.05 carbon];
        fid=imaging(spin_system,@ddf_sequence,parameters);
        plot(1e3*cumsum(parameters.duration),unwrap(angle(fid)));

    end
    kxlabel('time, ms');
    kylabel([sys.isotopes{q} ' phase, rad']);
    klegend({'passive carbon','active carbon'});
    kgrid();

end

end


