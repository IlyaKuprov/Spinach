% Test: interfaces/pulseq | Pulseq timing and complex signals
% Checks the resonant 1.4.1 reader and imaging sequence. Syntax:
%
%                     result=test_pulseq()
%
% Outputs:
%
%    result - analytic phase, clock, file rejection, and coupled
%             proton midpoint convergence checks
%
% talos@spindynamics.org

function result=test_pulseq()

% Make a disposable sequence with non-contiguous IDs
result=new_test_result('interfaces/pulseq','Pulseq timing and complex signals',...
                       'complex proton signals resolve receiver and gradient signs.');
filename=[tempname '.seq'];
cleanup=onCleanup(@()delete(filename));
header=["[VERSION]";"major 1";"minor 4";"revision 1";"[DEFINITIONS]";...
        "BlockDurationRaster 1e-5";"RadiofrequencyRasterTime 1e-6";...
        "GradientRasterTime 1e-5";"AdcRasterTime 1e-7";"[BLOCKS]"];
lines=[header;"3 11 7 0 0 0 0 0";"8 2 0 0 0 0 5 0";...
       "[RF]";"7 2500 1 2 3 0 0 0";"[ADC]";"5 1 12500 0 0 0";...
       "[SHAPES]";"shape_id 1";"num_samples 2";"1";"1";...
       "shape_id 2";"num_samples 2";"0";"0";...
       "shape_id 3";"num_samples 2";"0";"100"];

% Reject missing shapes, incomplete runs, overrun, offset, and extension
bad=["2500 9 2";"num_samples 4";"5 2 12500";"12500 0 1";"0 5 1"];
old=["2500 1 2";"num_samples 2";"5 1 12500";"12500 0 0";"0 5 0"];
for n=1:numel(bad)

    % Require a diagnostic from the reader
    writelines(replace(lines,old(n),bad(n)),filename);
    rejected=false;
    try
        pulseq_read(filename);
    catch err
        rejected=strcmp(err.stack(1).name,'pulseq_read');
    end
    result=test_true(result,char(bad(n)),rejected,'invalid event must not propagate.');

end

% A stationary spin in the last voxel is at +64 mm
sys.magnet=1;
sys.isotopes={'1H'};
inter.zeeman.scalar={0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);
parameters.spins={'1H'};
parameters.offset=0;
parameters.dims=0.128;
parameters.npts=11;
parameters.deriv={'period',3};
parameters.diff=0;
parameters.rlx_op={};
parameters.rlx_ph={};
parameters.coil_ph={ones(11,1)};
parameters.rho0_ph={[zeros(10,1);1]};
parameters.coil_st={coil_state(spin_system,'L-','1H')};
parameters.rho0_st={state(spin_system,'Lz','1H')};
parameters.max_step=1e-5;
unit=parameters.coil_st{1}'*state(spin_system,'Lx','1H');

% Rotate transmit and receiver independently
for n=1:3

    % Set either phase to a quarter turn
    trial=lines;
    if n==2
        trial=replace(lines,"3 0 0 0","3 0 0 1.5707963267948966");
    elseif n==3
        trial=replace(lines,"12500 0 0 0","12500 0 0 1.5707963267948966");
    end
    writelines(trial,filename);
    parameters.seq=pulseq_read(filename);
    out=imaging(spin_system,@pulseq_acquire,parameters);

    % Check the whole complex amplitude and the single dwell
    expected=1i*exp(1i*pi*((n==2)-(n==3))/2);
    result=test_close(result,'quadrature',out.fid/unit,expected,1e-10,0,...
                      'physical x field rotates +z to +y.');
    result=test_close(result,'single ADC',[out.t out.block],[116.25e-6 8],0,0,...
                      'include the idle tail and half a dwell.');

end

% The plateau gives a signed quarter turn per dwell
parameters.rho0_st={state(spin_system,'Lx','1H')};
for signum=[1 -1]

    % Include the rising edge before the readout
    trial=[header;"1 6 0 4 0 0 5 0";"[TRAP]";...
           "4 "+string(signum*312500)+" 10 40 10 0";"[ADC]";"5 3 12500 10 0 0"];
    writelines(trial,filename);
    parameters.seq=pulseq_read(filename);
    out=imaging(spin_system,@pulseq_acquire,parameters);
    expected=exp(-2i*pi*signum*20000*(out.t-5e-6));
    result=test_close(result,'gradient',out.fid/unit,expected,1e-10,0,...
                      'integrate the linear ramp and sample at dwell centres.');

end

% Refine a uniform slab independently of the time step
slab=parameters;
errors=zeros(3,1);
for n=1:3

    % Trapezoidal spatial weights on the endpoint-inclusive grid
    intervals=10*2^(n-1);
    slab.npts=intervals+1;
    slab.coil_ph={ones(intervals+1,1)};
    slab.rho0_ph={[0.5;ones(intervals-1,1);0.5]/intervals};
    out=imaging(spin_system,@pulseq_acquire,slab);
    phase=2*pi*20000*(out.t-5e-6);
    errors(n)=norm(out.fid/unit-sin(phase)./phase);

end
result=test_true(result,'spatial convergence',all(diff(errors)<0),...
                 'the slab average converges to the integral of a phase ramp.');

% Two chemically distinct coupled protons under a simultaneous RF and ramp
sys.isotopes={'1H','1H'};
inter.zeeman.scalar={0,10};
inter.coupling.scalar=cell(2);
inter.coupling.scalar{1,2}=100;
spin_system=test_spin_system(sys,inter,bas);
parameters.rho0_st={state(spin_system,'Lz','1H')};
parameters.coil_st={coil_state(spin_system,'L-','1H')};
trial=[replace(header,"Time 1e-6","Time 1e-5");"1 20 7 4 0 0 0 0";"2 3 0 0 0 0 5 0";...
       "[TRAP]";"4 20000 100 0 100 0";"[ADC]";"5 3 10000 0 0 0";...
       "[RF]";"7 2500 1 2 0 0 0 0";"[SHAPES]";...
       "shape_id 1";"num_samples 10";"1";"0";"0";"7";...
       "shape_id 2";"num_samples 10";"0";"0";"8"];
writelines(trial,filename);
parameters.seq=pulseq_read(filename);

% Construct the endpoint spin Hamiltonian independently
H=full(hamiltonian(assume(spin_system,'nmr')));
X=full(operator(spin_system,'Lx','1H'));
Z=full(operator(spin_system,'Lz','1H')+1e-5*operator(spin_system,'Lz',2));
traces=zeros(3,3);
for n=1:3

    % Refine the simultaneous RF and gradient interval
    parameters.max_step=10e-6/2^(n-1);
    out=imaging(spin_system,@pulseq_acquire,parameters);
    traces(:,n)=out.fid;
    rho=parameters.rho0_st{1};
    steps=10*2^(n-1);
    for k=1:steps
        L=H-2*pi*(2500*X+1280*(k-0.5)*Z/steps);
        rho=expm(-1i*parameters.max_step*L)*rho;
    end

    % The 10 ppm shift also scales the second proton gradient
    for k=steps:-1:1
        L=H-2*pi*1280*(k-0.5)*Z/steps;
        rho=expm(-1i*parameters.max_step*L)*rho;
    end

    % Sample the free induction decay directly
    reference=zeros(3,1);
    for k=1:3
        reference(k)=parameters.coil_st{1}'*expm(-1i*(k-0.5)*1e-5*H)*rho;
    end
    result=test_close(result,'coupled trace',traces(:,n),reference,1e-9,0,...
                      'direct spin-space exponentials at the endpoint voxel.');

end

% The leading midpoint error scales as the square of the step
ratio=norm(traces(:,1)-traces(:,2))/norm(traces(:,2)-traces(:,3));
result=test_close(result,'midpoint order',ratio,4,0.05,0,...
                  'halving the ramp step quarters the leading error.');

end

