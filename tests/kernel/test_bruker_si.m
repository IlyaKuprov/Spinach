% Test: kernel/bruker_si | Sensitivity-improved HMQC and HSQC pathways
% Checks both indirect coherence orders of a matched CH pair. Syntax:
%
%                    result=test_bruker_si()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% At matched delays the two carbon orders transfer equally on resonance.
% Proton inversion refocuses J during t1, leaving only the carbon phase
% exp(-1i*q*omega*t1) for order q. Allow for propagation round-off.

function result=test_bruker_si()

% State the transfer and phase requirements
result=new_test_result('kernel/bruker_si',...
                       'Sensitivity-improved HMQC and HSQC pathways',...
                       'both carbon orders must reach the proton receiver.');

% Build an isolated CH pair
sys.magnet=9.4;
sys.isotopes={'1H','13C'};
inter.zeeman.scalar={0,0};
inter.coupling.scalar={[],140;[],[]};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Match the transfer delays to the coupling
parameters.spins={'13C','1H'};
parameters.J=140;
parameters.trim_angle=0;
parameters.si_time=1/(4*parameters.J);
parameters.decouple_f1={'1H'};
parameters.decouple_f2={'13C'};
parameters.npoints=[5 4];
parameters.sweep=[800 2000];

% Check both sensitivity-improved sequences
sequences={@hmqcetgpsi,@hsqcetgpsi};
for n=1:numel(sequences)

    % Compare the two on-resonance transfers
    name=func2str(sequences{n});
    parameters.offset=[0 0];
    fid=liquid(spin_system,sequences{n},parameters,'nmr');
    result=test_true(result,[name ' transfer'],abs(fid.neg(1))>1e-10,...
                     'matched delays give non-zero proton signal');
    result=test_close(result,[name ' balance'],abs(fid.pos(1)),abs(fid.neg(1)),...
                      1e-10,1e-10,'opposite carbon orders transfer equally');

    % Compare indirect evolution with the signed carbon frequency
    parameters.offset=[50 0];
    fid=liquid(spin_system,sequences{n},parameters,'nmr');
    phase=2*pi*parameters.offset(1)*(0:parameters.npoints(1)-1)/parameters.sweep(1);
    result=test_true(result,[name ' offset transfer'],min(abs([fid.pos(1) fid.neg(1)]))>1e-10,...
                     'both pathways must survive off resonance');
    result=test_close(result,[name ' positive order'],fid.pos(1,:),fid.pos(1)*exp(-1i*phase),...
                      1e-10,1e-10,'positive order acquires negative phase');
    result=test_close(result,[name ' negative order'],fid.neg(1,:),fid.neg(1)*exp(1i*phase),...
                      1e-10,1e-10,'negative order acquires positive phase');

end

end

