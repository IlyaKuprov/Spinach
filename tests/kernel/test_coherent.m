% Test: kernel/coherent | Truncated coherent states
% Checks the Poisson populations and relative phases of a bright
% resonator mode across the double precision factorial limit. Syntax:
%
%                  result=test_coherent()
%
% Outputs:
%
%    result - comparisons with the truncated Poisson distribution
%
% ilya.kuprov@weizmann.ac.il

function result=test_coherent()

% Use a mode with appreciable population above occupation 170
result=new_test_result('kernel/coherent','Truncated coherent states',...
                       'The cutoff is set by the mode, not factorial overflow.');
sys.magnet=0;
sys.isotopes={'C260'};
bas.approximation={'none'};

% Construct independent Poisson probabilities for amplitude 13*1i
prob=exp(-169)*cumprod([1 169./(1:259)]);
ket=(1i).^(0:259).*sqrt(prob/sum(prob));
expected=ket.'*conj(ket);

% Check both representations against the same projector
for formalism={'zeeman-hilb','zeeman-liouv'}

    % Prepare the resonator in the selected basis
    bas.formalism=formalism{1};
    spin_system=test_spin_system(sys,struct(),bas);
    rho=coherent(spin_system,1,13*1i);

    % A single-precision amplitude should retain its precision
    amplitude=13i*ones(1,'single');
    low=coherent(spin_system,1,amplitude);
    result=test_true(result,'native projector',isa(low,'single'),...
                     'the coherent projector follows the amplitude precision');
    result=test_close(result,'single projector',low(:),expected(:),1e-5,0,...
                      'the single-precision recurrence reproduces the Poisson law');

    % Compare populations and coherences in column order
    result=test_close(result,formalism{1},rho(:),expected(:),1e-13,0,...
                      'all retained Fock levels contribute with their relative phases');

end

end

