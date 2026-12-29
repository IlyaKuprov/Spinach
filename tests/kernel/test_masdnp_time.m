% Test: kernel/masdnp_time | Fractional MAS DNP irradiation
% Tests resonant electron nutation during rotor averaging. Syntax:
%
%                   result=test_masdnp_time()
%
% Outputs:
%
%    result - checks against exact longitudinal projections
%
% The electron rotates by 3*pi/2 per period, not the principal
% angle -pi/2. The two agree only at complete rotor periods.
% The absolute tolerance allows for numerical propagation error.

function result=test_masdnp_time()

% Initialise the test result
result=new_test_result('kernel/masdnp_time','Fractional MAS DNP irradiation',...
                       'the irradiation must retain the full nutation angle.');

% Isotropic electron without relaxation
sys.magnet=1;
sys.isotopes={'E'};
inter.temperature=100;
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Resonant microwave field and longitudinal detection
parameters.spins={'E'};
parameters.rate=12500;
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.max_rank=1;
parameters.mw_pwr=3*pi*parameters.rate/2;
parameters.mw_frq=spin('E')/(2*pi);
parameters.grid='single_crystal';
parameters.coil=coil_state(spin_system,'Lz','E');

% Include a slice boundary, a period boundary, and a split slice
for cycles=[1/3 1 11/6]

    % Compare three longitudinal projections with the rotor average
    parameters.mw_time=cycles/parameters.rate;
    ratio=masdnp(spin_system,parameters);
    exact=mean(cos(3*pi*(cycles+(0:2)/3)/2));
    result=test_close(result,[num2str(cycles) ' periods'],ratio,exact,1e-8,0,...
                      'resonant longitudinal magnetisation follows a cosine.');

end

% Integer frequencies still give fractional slice durations
parameters.rate=intmax('uint8');
parameters.mw_pwr=3*pi*255/2;
parameters.mw_time=1/(3*255);
ratio=masdnp(spin_system,parameters);
result=test_close(result,'integer rate',ratio,-1/3,1e-8,0,...
                  'one third of a turn must not round to zero.');

% Whole seconds need not give a whole number of turns
parameters.rate=12500.25;
parameters.mw_pwr=3*pi*parameters.rate/2;
parameters.mw_time=ones(1,'uint8');
ratio=masdnp(spin_system,parameters);
result=test_close(result,'integer time',ratio,-sin(3*pi/8)/3,1e-8,0,...
                  'a quarter turn remains after 12500 full turns.');

% Retain a fractional slice at single precision
parameters.rate=11000;
parameters.mw_pwr=3*pi*parameters.rate/2;
parameters.mw_time=ones(1,'single')/6000;
ratio=masdnp(spin_system,parameters);
result=test_close(result,'single time',ratio,-sqrt(2)/6,8*eps('single'),0,...
                  'the nutation phase is sensitive to timing precision.');

end

