% Test: kernel/pcs_groups | PCS assignment completeness
% Checks that PCS fitting rejects repeated shift positions and
% unobserved shift pairs before scoring. Syntax:
%
%                    result=test_pcs_groups()
%
% Outputs:
%
%    result - exact checks of assignment diagnostics

function result=test_pcs_groups()

% Supply three shift pairs with one proton each
result=new_test_result('kernel/pcs_groups','PCS assignment completeness',...
                       'Each shift position must be used exactly once.');
parameters.hfcs=repmat({diag([1 0 -1])},1,3);
parameters.isotopes={'1H','1H','1H'};
parameters.spin_groups={1,2,3};
parameters.d_shifts=[1 2 2];
parameters.p_shifts=[3 4 5];
parameters.d_ambig={1};
parameters.p_ambig={1};

% Overlapping swaps overwrite a destination on either side
for field={'d_ambig','p_ambig'}

    % Introduce an overlap on one side only
    bad=parameters;
    bad.(field{1})={[1 2],[2 3]};

    % Check the diagnostic for this side
    rejected=false;
    try
        pcs_combi_fit(bad);
    catch err
        rejected=contains(err.message,['distinct within parameters.' field{1}]);
    end
    result=test_true(result,field{1},rejected,...
                     'overlapping shift permutations must be rejected');

end

% Matching isotope counts cannot compensate for a missing observation
parameters.spin_groups{3}=[];
parameters.isotopes(3)=[];
rejected=false;
try
    pcs_combi_fit(parameters);
catch err
    rejected=contains(err.message,'nonempty spin group');
end
result=test_true(result,'empty group',rejected,...
                 'every shift pair must contribute to the fit');

end

