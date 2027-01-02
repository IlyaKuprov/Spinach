% Test: kernel/esr_amplitudes | Dipolar ESR signal amplitudes
% Checks probe detection in spin spaces of unequal size. Syntax:
%
%                   result=test_esr_amplitudes()
%
% Outputs:
%
%    result - checks against the two-spin DEER modulation and
%             isotropically damped RIDME quadratures
%
% The second electron pair has a spectator proton. The probe coil
% observes both pairs in DEER and only the second pair in RIDME.
%
% talos@spindynamics.org

function result=test_esr_amplitudes()

% Initialise the test result
result=new_test_result('kernel/esr_amplitudes','Dipolar ESR signal amplitudes',...
                       'Spectator spins must not change the probe sensitivity.');

% Two electron pairs with unequal concentrations and dimensions
sys.magnet=0.34;
sys.isotopes={'E','E','E','E','1H'};
inter.chem.parts={1:2,3:5};
inter.chem.concs=[0.7 0.3];
bas.approximation={'none','none'};
formalisms={'sphten-liouv','zeeman-liouv','zeeman-hilb'};

% Compare to the analytical secular two-spin response
for k=1:numel(formalisms)

    % Set the two dipolar coupling frequencies in hertz
    bas.formalism=formalisms{k};
    s=test_spin_system(sys,inter,bas);
    H=2*pi*1e6*(operator(s,{'Lz','Lz'},{1,2})+2*operator(s,{'Lz','Lz'},{3,4}));
    Z=sparse(size(H,1),size(H,2));

    % Observe the second pair with twice the probe sensitivity
    parameters.rho0=state(s,'Lz','E');
    parameters.coil_prob=coil_state(s,'L-',1)+2*coil_state(s,'L-',3);
    parameters.ex_prob=operator(s,'Lx',1)+operator(s,'Lx',3);
    parameters.ex_pump=operator(s,'Lx',2)+operator(s,'Lx',4);
    parameters.stepsize=25e-9;
    parameters.nsteps=4;
    parameters.output='brief';
    deer=deer_3p_hard_deer(s,parameters,H,Z,Z);

    % Each spin-half pair contributes i cos(2 pi J t)/4 at unit sensitivity
    phase=2*pi*1e6*parameters.stepsize*(0:parameters.nsteps);
    ref=1i*(0.7*cos(phase)+0.6*cos(2*phase))/4;
    result=test_close(result,[bas.formalism ' DEER'],deer.deer_trace,ref,1e-10,0,...
                      'the signal is the trace of the receiver with the density matrix');

    % RIDME uses a relaxation superoperator in Liouville space
    if k==3, continue; end

    % Relax the detected vector isotropically at one inverse microsecond
    rate=1e6;
    R=-rate*(operator(s,'Lx',3)^2+operator(s,'Ly',3)^2+operator(s,'Lz',3)^2)/2;
    parameters.rho0=state(s,'Lz',3)+state(s,'Lx',3)/2;
    parameters.probe_spin=3;
    parameters.nsteps=[2 2];
    parameters.tmix=1e-6;
    out=ridme(s,parameters,Z,R,Z);

    % The two y rotations invert both quadratures relative to the x cycle
    time=2*sum(parameters.nsteps)*parameters.stepsize+parameters.tmix;
    ref=0.3*(1/4+1i/8)*exp(-rate*time)*ones(1,sum(parameters.nsteps)+1);
    channels={'pxpxpx','pypypx','mxmxpx','mymypx'};
    for n=1:numel(channels)

        % Check the complete phase-resolved trace
        signal=out.(channels{n});
        result=test_close(result,[bas.formalism ' ' channels{n}],...
                          signal.real+1i*signal.imag,(-1)^(n+1)*ref,1e-10,0,...
                          'a spin-half transverse state has a quarter of a unit of signal');

    end

end

end

