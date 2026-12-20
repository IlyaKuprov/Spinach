% Test: kernel/levelpop | Weak-field Zeeman polarisation
% Checks the spin-half population difference against the exact
% two-level Boltzmann result. Syntax:
%
%                  result=test_levelpop()
%
% Outputs:
%
%    result - regression test result with explanatory messages
%
% ilya.kuprov@weizmann.ac.il

function result=test_levelpop()

% Announce the test target
result=new_test_result('kernel/levelpop','Weak-field Zeeman polarisation',...
                       'Adjacent populations may round to equality without losing the polarisation.');

% Probe both field directions and exact degeneracy
for field=[-1e-14 0 1e-14]

    % For spin one half the normalised difference is tanh of half the gap
    [E,~,dP]=levelpop('1H',field,300);
    ref=tanh(diff(E)/2);

    % Scale the absolute tolerance to the polarisation, not the populations
    result=test_close(result,sprintf('Field %g T',field),dP,ref,1e-14*abs(ref),0,...
                      'The signed polarisation must survive at weak fields.');

end

end

