% Liquid-state CW ENDOR of the 2-methoxy-1,4-benzoquinone radical
% for comparison with Figure 2 in http://dx.doi.org/10.1002/mrc.1260280313
%
% The approximate initial state weights proton Lz terms by the
% absolute isotropic hyperfine couplings. The plot shows the first
% derivative of the negative spectral magnitude against laboratory
% proton frequency in MHz, not an offset from resonance.
%
% Calculation time: seconds
%
% ledwards@cbs.mpg.de
% ilya.kuprov@weizmann.ac.il

function endor_benzoquinone()

% Magnet field
sys.magnet=0.33;

% Isotopes and interactions
sys.isotopes={'E','1H','1H','1H','1H','1H','1H'};
inter.zeeman.scalar={2.004577 0 0 0 0 0 0};
inter.coupling.scalar=cell(7,7);
inter.coupling.scalar{2,1}=mt2hz(0.08); 
inter.coupling.scalar{3,1}=mt2hz(0.08); 
inter.coupling.scalar{4,1}=mt2hz(0.08); 
inter.coupling.scalar{5,1}=mt2hz(-0.059); 
inter.coupling.scalar{6,1}=mt2hz(-0.364); 
inter.coupling.scalar{7,1}=mt2hz(-0.204); 

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'none'};
bas.sym_group={{'S3'}};
bas.sym_spins={{[2 3 4]}};

% Sequence parameters
parameters.offset=0;
parameters.sweep=50e6;
parameters.npoints=1024;
parameters.zerofill=4096;
parameters.spins={'1H'};
parameters.axis_units='MHz';
parameters.derivative=1;

% Enable zero track elimination
sys.enable={'zte'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Simulation
fid=liquid(spin_system,@endor_cw,parameters,'esr');

% Crude apodisation
fid=apodisation(spin_system,fid-mean(fid),{{'kaiser',20}});

% Fourier transform
spectrum=fftshift(fft(fid,parameters.zerofill));

% Plotting
kfigure(); plot_1d(spin_system,-abs(spectrum),parameters);
kxlabel('$^{1}$H frequency / MHz');

end

