% DPFGSE signal selection example for a solution of GABA
% in water. Gradients and soft pulses are done explicitly.
%
% Simulation time: minutes, faster with a Tesla V100 GPU.
%
% a.j.allami@soton.ac.uk
% p.lally@soton.ac.uk
% ilya.kuprov@weizmann.ac.il

function dpfgse_signal_select()

% Isotopes
sys.isotopes={'1H','1H','1H','1H','1H','1H','1H'};

% Magnet (Tesla)
sys.magnet=5.9;

% Chemical shifts (ppm)
inter.zeeman.scalar={3.00 3.00 1.88 1.88 2.28 2.28 4.80};

% J-couplings (Hz)
inter.coupling.scalar{1,3}=7.36;
inter.coupling.scalar{1,4}=7.36;
inter.coupling.scalar{2,3}=7.36;
inter.coupling.scalar{2,4}=7.36;
inter.coupling.scalar{3,5}=7.58;
inter.coupling.scalar{3,6}=7.58;
inter.coupling.scalar{4,5}=7.58;
inter.coupling.scalar{4,6}=7.58;
inter.coupling.scalar{7,7}=0;

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'IK-2'};
bas.prox_level={1};
bas.connectivity={'scalar_couplings'};

% Disable path tracing
sys.disable={'pt','krylov'};

% Enable zero track elimination, with optional GPU arithmetic
sys.enable={'zte'};

% sys.enable={'zte','gpu'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Sequence parameters
parameters.spins={'1H'};
parameters.decouple={};
parameters.offset=800;
parameters.sweep=1200;
parameters.npoints=512;
parameters.zerofill=2048;
parameters.axis_units='Hz';
parameters.invert_axis=1;
parameters.g_amp=[1e-3 1.5e-3];
parameters.g_dur=1e-3;

% Signal selection
pulse_nsteps=10;
parameters.max_rank=2;
parameters.rf_phi=0;
parameters.rf_frq_list=750*ones(1,pulse_nsteps);
parameters.rf_amp_list=2*pi*340*pulse_shape('gaussian',pulse_nsteps);     
parameters.rf_dur_list=(10e-3/pulse_nsteps)*ones(1,pulse_nsteps);

% Resolve the unrefocused water phase (about 401 radians across the sample)
parameters.dims=0.30;
parameters.npts=513;
parameters.deriv={'period',3};

% Relaxation phantoms and operators
parameters.rlx_ph={}; parameters.rlx_op={};

% Uniform initial magnetisation
parameters.rho0_ph={ones(parameters.npts,1)};
parameters.rho0_st={state(spin_system,'Lz','1H')};

% Average over the sample using composite Simpson weights at detection
weights=ones(parameters.npts,1);
weights(2:2:end-1)=4;
weights(3:2:end-2)=2;
parameters.coil_ph={weights/sum(weights)};
parameters.coil_st={coil_state(spin_system,'L+','1H')};

% No diffusion or flow
parameters.u=zeros(parameters.npts,1);
parameters.diff=0;

% Use endpoint gradients for Simpson quadrature instead of transport cell centres
G=complex(inflate(g2fplanck(spin_system,parameters)));
sequence=@(sys,par,H,R,K,~,F)dpfgse_select(sys,par,H,R,K,G,F);

% Run simulation
fid=imaging(spin_system,sequence,parameters);

% Apodisation
fid=apodisation(spin_system,fid,{{'exp',6}});

% Run the Fourier transform
spectrum=fftshift(fft(fid,parameters.zerofill));

% Plotting
kfigure(); plot_1d(spin_system,real(spectrum),parameters);

end

