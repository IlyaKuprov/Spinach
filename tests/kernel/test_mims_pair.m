% Test: kernel/mims_pair | Mims ENDOR of a resonant spin-half pair
% Tests stimulated echo pathway selection. Syntax:
%
%                  result=test_mims_pair()
%
% Outputs:
%
%   result - regression test result with explanatory messages
%
% For secular coupling A, the two electron manifolds shift the
% nuclear frequency by +/-A/2. Storage and readout each contribute
% a factor sin(pi*A*tau). A 1e-10 norm tolerance allows for round-off
% in the pulse rotations and 40 steps of propagation.

function result=test_mims_pair()

% State the physical target
result=new_test_result('kernel/mims_pair','Mims ENDOR of a resonant spin-half pair',...
                       'The doublet must vanish at a Mims blind spot.');

% Specify a resonant electron and a proton
sys.isotopes={'E','1H'};
sys.magnet=0.35;
inter.coupling.scalar={[],1e6;[],[]};
bas.approximation={'none'};

% Resolve both nuclear lines on the acquisition grid
parameters.sweep=20e6;
parameters.npoints=40;
t=(0:parameters.npoints-1)'/parameters.sweep;
modulation=(cos(2*pi*4.5e6*t)+cos(2*pi*5.5e6*t))/2;

% Check both full Liouville bases
for formalism={'sphten-liouv','zeeman-liouv'}

    % Build the secular Hamiltonian without relaxation or exchange
    bas.formalism=formalism{1};
    spin_system=test_spin_system(sys,inter,bas);
    H=2*pi*(5e6*operator(spin_system,'Lz',2)+...
            1e6*operator(spin_system,{'Lz','Lz'},{1,2}));
    Z=sparse(16,16);

    % At maximum transfer the detected L+ component equals that of Lx
    coil=coil_state(spin_system,'L+','electrons');
    reference=(coil'*state(spin_system,'Lx','electrons'))*modulation;

    % Check the echo at maximum sensitivity
    parameters.tau=0.5e-6;
    fid=endor_mims(spin_system,parameters,H,Z,Z);
    result=test_close(result,[bas.formalism ' doublet'],fid,reference,1e-10,0,...
                      'The rephasing pathway gives two equal cosine components.');

    % Check the first non-trivial blind spot
    parameters.tau=1e-6;
    fid=endor_mims(spin_system,parameters,H,Z,Z);
    result=test_close(result,[bas.formalism ' blind spot'],fid,zeros(size(t)),1e-10,0,...
                      'Storage produces no antiphase order at A*tau=1.');

end

end

