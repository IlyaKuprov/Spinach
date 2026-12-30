% Test: kernel/cyprinol | Cyprinol C2 methylene
% Checks the carbon-bound proton count and C2 couplings. Syntax:
%
%                    result=test_cyprinol()
%
% Outputs:
%
%    result - regression test result with explanatory messages
%
% Four rings leave 48 hydrogens on the saturated C27 skeleton.
% Five belong to hydroxyl groups omitted from the model.

function result=test_cyprinol()

% Check the isotope blocks and interaction dimensions
result=new_test_result('kernel/cyprinol','Cyprinol C2 methylene',...
                       'C2 must have two protons despite their coincident shifts.');
[sys,inter]=cyprinol();
J=inter.coupling.scalar;
result=test_true(result,'spin inventory',...
                 isequal(size(sys.isotopes),[1 70])&&...
                 all(strcmp(sys.isotopes(1:43),'1H'))&&...
                 all(strcmp(sys.isotopes(44:70),'13C'))&&...
                 numel(inter.zeeman.scalar)==70&&isequal(size(J),[70 70]),...
                 'The model contains 43 carbon-bound protons and 27 carbons.');

% Check the one-bond and two-bond estimates for both protons
sites=find(cellfun(@(x)isequal(x,150),J(45,1:43)));
result=test_true(result,'C2 methylene',...
                 isequal(sites,[4 43])&&...
                 isequal(inter.zeeman.scalar(sites),{1.64 1.64})&&...
                 isequal(J([44 46],sites),{40 40;40 40}),...
                 'Both C2 protons couple to C2 and its neighbours C1 and C3.');

end

