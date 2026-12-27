% Test: kernel/pcs_ambiguity | Independent PCS assignment blocks
% Checks the effect of ambiguity cell orientation on a PCS fit. Syntax:
%
%                   result=test_pcs_ambiguity()
%
% Outputs:
%
%    result - regression result with explanatory messages

function result=test_pcs_ambiguity()

% Initialise the result
result=new_test_result('kernel/pcs_ambiguity','Independent PCS assignment blocks',...
                       'Check that neither shift table exchanges assignments between blocks.');

% Use five distinct proton shifts and a basis of traceless hyperfine tensors
parameters.hfcs={diag([1 0 -1]),diag([0 1 -1]),[0 1 0; 1 0 0; 0 0 0],...
                 [0 0 1; 0 0 0; 1 0 0],[0 0 0; 0 0 1; 0 1 0]};
parameters.spin_groups={1,2,3,4,5};
parameters.isotopes=repmat({'1H'},1,5);
parameters.d_shifts=[3.62 2.65 2.86 4.95 4.10];
parameters.p_shifts=[6.5 -56.9 -21.7 -23.0 11.4];

% Vary the two assignment tables independently
for field={'d_ambig','p_ambig'}

    % Fit the row and column layouts of the same two blocks
    parameters.d_ambig={1};
    parameters.p_ambig={1};
    parameters.(field{1})={[1 2],[3 4]};
    [d_row,p_row,theo_row,expt_row]=pcs_combi_fit(parameters);
    parameters.(field{1})={[1 2];[3 4]};
    [d_col,p_col,theo_col,expt_col]=pcs_combi_fit(parameters);

    % Require identical shifts and PCS for both layouts
    result=test_true(result,field{1},isequal(d_row,d_col)&&isequal(p_row,p_col)&&...
                     isequal(theo_row,theo_col)&&isequal(expt_row,expt_col),...
                     'cell orientation must not change the fit');

    % Compare each pair independently and leave the last group fixed
    for k={[1 2],[3 4],5}
        shifts=[d_col(k{1});p_col(k{1})];
        input_shifts=[parameters.d_shifts(k{1});parameters.p_shifts(k{1})];
        result=test_close(result,mat2str(k{1}),sort(shifts,2),sort(input_shifts,2),0,0,...
                          'each shift must stay in its own block');
    end

end

end

