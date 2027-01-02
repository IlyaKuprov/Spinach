% Test: kernel/fse_offset | Static offset refocusing in fast spin echoes
% Compare complex echo-centre ratios for a stationary proton phantom at
% resonance and at 125 Hz offset. Syntax:
%
%                 result=test_fse_offset()
%
% Outputs:
%
%   result - checks on the phase and amplitude of successive echoes

function result=test_fse_offset()

% Build a non-relaxing proton system
result=new_test_result('kernel/fse_offset','Static offset refocusing in fast spin echoes',...
                       'Ideal inversions must cancel static offset phase at every readout centre.');
sys.magnet=5.9;
sys.isotopes={'1H'};
inter.zeeman.scalar={0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Prepare a uniform stationary phantom
parameters.npts=[10 10];
parameters.dims=[0.1 0.1];
parameters.deriv={'period',3};
parameters.spins={'1H'};
parameters.decouple={};
parameters.rlx_ph={};
parameters.rlx_op={};
parameters.rho0_ph={ones(parameters.npts)};
parameters.rho0_st={state(spin_system,'Lz','1H')};
parameters.coil_ph={ones(parameters.npts)};
coil=coil_state(spin_system,'L+','1H');

% Keep the encoding intervals but remove spatial phase
parameters.image_size=[5 5];
parameters.pe_grad_amp=0;
parameters.ro_grad_amp=0;
parameters.pe_grad_dur=1e-3;
parameters.ro_grad_dur=4e-3;
offsets=[0 125];
centres=zeros(3,2);
for n=1:2

    % Recover both quadratures from the real image output
    parameters.offset=offsets(n);
    parameters.coil_st={coil};
    x=imaging(spin_system,@fse,parameters);
    parameters.coil_st={1i*coil};
    y=imaging(spin_system,@fse,parameters);

    % Sum over readout pixels to select the echo centre in each row
    profile=fftshift(ifft(sum(x-1i*y,2)));
    centres(:,n)=profile(2:4);

end

% Cancel the common window, echo polarity, and image shift row by row
ratio=centres(:,2)./centres(:,1);
result=test_close(result,'Echo centres',ratio,ones(3,1),1e-9,0,...
                  'Static offset phase cancels between equal half-echo intervals.');

end

