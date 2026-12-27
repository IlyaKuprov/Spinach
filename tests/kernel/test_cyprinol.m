% Test: kernel/cyprinol | Cyprinol one-bond carbon-proton couplings
% Checks the one-bond estimates in the cyprinol model. Syntax:
%
%                    result=test_cyprinol()
%
% Outputs:
%
%    result - regression test result with explanatory messages

function result=test_cyprinol()

% Retrieve the scalar coupling table
result=new_test_result('kernel/cyprinol','Cyprinol one-bond couplings',...
                       'Each proton must have one directly bonded carbon.');
[~,inter]=cyprinol();
couplings=inter.coupling.scalar;

% Check the C3-H3 assignment and its neighbouring carbons
result=test_true(result,'H3 coupling pattern',...
                 isequal(couplings(44:46,3),{40;150;40})&&isempty(couplings{3,45}),...
                 'Only C3 should have a one-bond coupling to H3, stored once.');

% Check all directly bonded pairs in the carbon-proton block
direct=cellfun(@(x)isequal(x,150),couplings(43:69,1:42));
result=test_true(result,'One bond per proton',all(sum(direct,1)==1),...
                 'Each proton should have one 150 Hz coupling estimate.');

end

