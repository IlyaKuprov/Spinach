% Test: kernel/ovt_sweep | Overtone sweep precision
% Compare a one-Hz nitrogen-14 overtone interval across numeric
% representations of the same offsets. Syntax:
%
%                  result=test_ovt_sweep()
%
% Outputs:
%
%    result - regression checks for the acquired spectra

function result=test_ovt_sweep()

% Test record
result=new_test_result('kernel/ovt_sweep','Overtone sweep precision',...
                       'The offset class must not collapse the acquisition interval.');

% Nitrogen-14 in the laboratory frame
sys.magnet=14.1;
sys.isotopes={'14N'};
sys.parallel={'processes',1};
sys.output='hush';
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=create(sys,struct());
spin_system=basis(spin_system,bas);

% Damped double-quantum coherence
H=-spin('14N')*sys.magnet*operator(spin_system,'Lz','14N');
R=-speye(size(H));
K=sparse(size(H,1),size(H,2));
parameters.spins={'14N'};
parameters.rho0=state(spin_system,'T2,-2','14N');
parameters.coil=parameters.rho0;
parameters.npoints=2;

% Resolve the two endpoints with double offsets
parameters.sweep=[0 1];
reference=overtone_a(spin_system,parameters,H,R,K);
result=test_true(result,'distinct endpoints',abs(reference(1))>abs(reference(2)),...
                 'the resonant signal must exceed the off-resonance signal');

% The same offsets must give the same spectrum
for kind={'single','int16'}

    % Change only the offset representation
    parameters.sweep=cast([0 1],kind{1});
    spectrum=overtone_a(spin_system,parameters,H,R,K);
    result=test_true(result,kind{1},isequal(spectrum,reference),...
                     'exactly representable offsets must give identical spectra');

end

end

