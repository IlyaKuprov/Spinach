% Test: kernel/epi_timing | Echo-planar readout timing
% Checks the decay between successive EPI lines. Syntax:
%
%                  result=test_epi_timing()
%
% Outputs:
%
%    result - comparisons with uniform exponential decay

function result=test_epi_timing()

% Keep slice displays invisible
cleaner=test_graphics(); %#ok<NASGU>
result=new_test_result('kernel/epi_timing','Echo-planar readout timing',...
                       'Each readout spans one gradient duration.');

% Prepare a homogeneous proton phantom
sys.magnet=1;
sys.isotopes={'1H'};
inter.zeeman.scalar={0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);
parameters.spins={'1H'};
parameters.image_size=[5 3];
parameters.pe_grad_amp=0;
parameters.ro_grad_amp=0;
parameters.pe_grad_dur=0.004;
parameters.ro_grad_dur=0.01;
rate=20;

% Calculate acquisition times from the end of the refocusing pulse
blip=parameters.pe_grad_dur/4;
readout=parameters.ro_grad_dur;
times=readout/2+(0:4)'*(readout+blip)+(0:2)*readout/2;
times(2:2:end,:)=fliplr(times(2:2:end,:));

% Predict the apodised image for a uniform transverse decay
parameters.npts=[2 2];
parameters.rho0=kron(ones(4,1),state(spin_system,'Lz','1H'));
parameters.coil=kron(ones(4,1),coil_state(spin_system,'L+','1H'));
signal=parameters.coil'*kron(ones(4,1),state(spin_system,'Lx','1H'));
fid=apodisation(spin_system,full(signal)*exp(-rate*times),{{'sqsin'},{'sqsin'}});
Z=sparse(16,16);
mri=epi_2d(spin_system,parameters,Z,-rate*speye(16),Z,{Z,Z},Z);
result=test_close(result,'2D image',mri,real(fftshift(fft2(ifftshift(fid)))),...
                  1e-10,1e-10,'the image includes only the prescribed decay');

% Excite the whole volume with a rectangular pulse
parameters.npts=[2 2 2];
parameters.dims=[1 1 1];
parameters.ss_grad_amp=0;
parameters.t_echo=0.01;
parameters.rf_frq_list=0;
parameters.rf_amp_list=500*pi;
parameters.rf_dur_list=0.001;
parameters.rf_phi=0;
parameters.rho0=kron(ones(8,1),state(spin_system,'Lz','1H'));
parameters.coil=kron(ones(8,1),coil_state(spin_system,'L+','1H'));
Z=sparse(32,32);
fid=epi_3d(spin_system,parameters,Z,-rate*speye(32),Z,{Z,Z,Z},Z);

% Eliminate the common slice preparation factor
ratios=abs(fid(2:end,2)./fid(1:end-1,2));
result=test_close(result,'3D line ratios',ratios,exp(-rate*(readout+blip))*ones(4,1),...
                  1e-10,1e-10,'both turns take one readout and one blip');

end

