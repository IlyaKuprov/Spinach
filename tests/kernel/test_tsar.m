% Test: kernel/tsar | TSAR terminal coherence
% Checks the complex TSAR matching map against an analytic spin-half
% double coherence. All generators commute: a sinusoidal rotor term
% integrates to zero over full turns, leaving only the final prefix.
% The two RF rotations add with the signed block durations. Syntax:
%
%                          result=test_tsar()
%
% Outputs:
%
%    result - regression checks for the map and RF block timing
%
% talos@spindynamics.org

function result=test_tsar()

% State the phase-sensitive prediction
result=new_test_result('kernel/tsar','TSAR terminal coherence',...
                       'a double coherence records both RF angles');

% Build a carbon-proton pair in Hilbert space
sys.magnet=9.4;
sys.isotopes={'13C','1H'};
inter.zeeman.scalar={0 0};
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Raise both spins in the x basis
parameters.heavy_x=operator(spin_system,'Lx',1);
parameters.proton_x=operator(spin_system,'Lx',2);
carbon_plus=operator(spin_system,'Ly',1)+1i*operator(spin_system,'Lz',1);
proton_plus=operator(spin_system,'Ly',2)+1i*operator(spin_system,'Lz',2);
parameters.coil=carbon_plus*proton_plus;
parameters.rho0=parameters.coil/size(carbon_plus,1);

% One rotor harmonic on carbon, sampled at three equally spaced phases
parameters.rate=1000;
H=cell(3,1);
for n=1:3
    H{n}=2*pi*parameters.rate*sin(2*pi*(n-1)/3)*parameters.heavy_x;
end

% Two turns followed by a reversed quarter-turn on both RF channels
parameters.ticks=4;
parameters.rf_ticks=[2*parameters.ticks -1];
parameters.heavy_rf=[0 1/6 1/3];
parameters.proton_rf=[0 1/4];
signal=tsar(spin_system,parameters,H,[],[]);

% Only the last midpoint contributes to the integrated drift angle
drift_angle=-2*pi*sin(pi/parameters.ticks)/parameters.ticks;
rf_angle=2*pi*sum(parameters.rf_ticks)/parameters.ticks*...
         (parameters.heavy_rf+parameters.proton_rf.');
reference=exp(-1i*(drift_angle+rf_angle))/size(H{1},1);

% Allow dot-product roundoff per tick on each side of the density matrix
tol=2*size(H{1},1)*sum(abs(parameters.rf_ticks))*eps*norm(reference,'fro');

% Compare the complex map with the analytic coherence
result=test_close(result,'complex RF map',signal,reference,tol,0,...
                  'a unit double coherence acquires the summed angles');

% Check that rotor phase is not reset inside a partial period
parameters.rf_ticks=[1 -1];
try
    tsar(spin_system,parameters,H,[],[]);
    rejected=false;
catch err
    rejected=strcmp(err.message,...
                    ['non-final blocks in parameters.rf_ticks must be '...
                     'multiples of parameters.ticks.']);
end
result=test_true(result,'fractional intermediate period',rejected,...
                 'a new RF block must start at a rotor boundary');

% Reject a fractional number of propagation ticks per rotor period
parameters.rf_ticks=-1;
parameters.ticks=1.5;
try
    tsar(spin_system,parameters,H,[],[]);
    rejected=false;
catch err
    rejected=strcmp(err.message,'parameters.ticks must be a positive integer.');
end
result=test_true(result,'fractional tick count',rejected,...
                 'a rotor period must contain an integer number of ticks');

end

