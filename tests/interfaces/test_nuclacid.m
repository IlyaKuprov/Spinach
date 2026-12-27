% Test: interfaces/nuclacid | Ribose proton assignment
% Checks RNA hydroxyl exclusion and DNA proton retention. Syntax:
%
%                    result=test_nuclacid()
%
% Outputs:
%
%     result - proton identity, shift, and coupling checks
%
% talos@spindynamics.org

function result=test_nuclacid()

% Describe the assignment contract
result=new_test_result('interfaces/nuclacid','Ribose proton assignment',...
                       'only carbon-bound sugar protons receive the supplied shifts.');

% Use a ribose fragment with conventional and legacy proton names
pdb_file=[tempname '.pdb'];
shift_file=[tempname '.txt'];
cleanup=onCleanup(@()delete(pdb_file,shift_file));
atoms=["ATOM     26  C2' GUA     1       5.680  -0.199  -2.100  1.00  0.00      A";...
       "ATOM     27  H2' GUA     1       6.341   0.611  -1.802  1.00  0.00      A";...
       "ATOM     28  O2' GUA     1       6.381  -1.306  -2.631  1.00  0.00      A";...
       "ATOM     29 HO2' GUA     1       6.565  -1.110  -3.550  1.00  0.00      A"];
writelines(sprintf("1\tC2'\t112.571\n1\tH2'\t4.956"),shift_file);
options.deut_list={};
for label={'GUA(1):H2p','GUA(1):H2pp'}

    % Check both missing-shift policies
    writelines(atoms,pdb_file);
    for policy={'keep','delete'}

        % Require the carbon proton at its original position
        options.noshift=policy{1};
        [sys,inter]=nuclacid(pdb_file,shift_file,options);
        result=test_true(result,[label{1} ' ' policy{1}],...
                         isequal(sys.labels,{'GUA(1):C2p',label{1}})&&...
                         isequal(inter.coordinates{2},[6.341 0.611 -1.802])&&...
                         isequal(inter.zeeman.scalar,{112.571,4.956})&&...
                         isequal(inter.coupling.scalar{1,2},180),...
                         'retain the assigned C-H pair and exclude the hydroxyl');

    end

    % Switch to legacy atom names
    atoms(2)=replace(atoms(2),"  H2'"," H2''");
    atoms(4)=replace(atoms(4),"HO2'"," H2'");

end

% Check explicit double-prime assignment precedence
writelines(sprintf("1\tC2'\t112.571\n1\tH2'\t4.956\n1\tH2''\t4.8"),shift_file);
[~,inter]=nuclacid(pdb_file,shift_file,options);
result=test_true(result,'exact shift',isequal(inter.zeeman.scalar,{112.571,4.8}),...
                 'prefer the explicit assignment for the legacy carbon proton');

% Replace the hydroxyl with a second carbon proton
atoms(3)="ATOM     28  H2'  DG     1       6.208  -1.034  -2.500  1.00  0.00      A";
writelines(replace(atoms(1:3),"GUA"," DG"),pdb_file);
[sys,inter]=nuclacid(pdb_file,shift_file,options);
result=test_true(result,'deoxyribose',isequal(sys.labels,{'DG(1):C2p','DG(1):H2pp','DG(1):H2p'})&&...
                 isequal(inter.zeeman.scalar,{112.571,4.8,4.956}),...
                 'both DNA protons keep their own assignments');

end

